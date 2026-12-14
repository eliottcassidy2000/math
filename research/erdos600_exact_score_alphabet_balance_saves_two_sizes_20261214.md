# Exact-score alphabet: balance itself forces the auxiliary signs

The [star-forest hardness reduction](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) and the subsequent [carry-free packing by color](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) use four additional physical sizes beyond the equation registers. **Only two are needed.** The reduction is parsimonious with at most **k+2 fiber sizes** for multicolored k-Clique, or **ceil(k/h)+2** when a fixed h color blocks are packed together. More strongly, for any fixed c, the cap-one base can be made **c-vertex-connected** while the eligible graph remains a star forest (including isolates), with the same alphabet and same exact score. All original size-at-least-two fibers are eligible.

## Physical realization: exhaust the sign capacity

Suppose nonnegative integers c_ij and signed targets U_i give d equations Σ_j c_ij x_j=U_i in signs x_j∈{−1,0,1}, and every solution has a known signed sum Q. Let A=Σ_ij c_ij. Choose an integer B>100(1+M+A+|Q|+Σ_i |U_i|), with M the number of variables. Put P=B^(d+1).

* Make one size-P center for every variable, and c_ij private size-(B^i−1) leaves at center j. Complete each of these edges with its own private size-one page.
* Add R=|A+Q| isolated balancing vertices of size P. They contribute zero to the original score.

The size alphabet is {1,P}∪{B^i−1:1≤i≤d}. All three fibers of each ordinary triangle stay nonempty under unit edits. Before and after the edit, any expanded edge has exactly as many pages as the current size of its unique page fiber in the cap-one **base**. Hence the expanded book cap rises by at most one. The original expanded lift need not itself be cap one.

The exact score on this weighted base is
```
P Σ y + Σ_i B^i Σ_j c_ij x_j
  + Σ y + Σ_(j,leaf l) x_j y_l,
```
where y are the A ordinary leaf signs and z are the R balancing signs. Physical links between anchors have no effect on the score. Prescribe
```
A P + Σ_i B^i U_i + Σ_i U_i + A.
```
Every signed residual at each position has absolute value strictly below B, including the units position. Repeated reduction modulo B and division first recovers the d equations and finally Σy=A. Thus every y is +1. The center signs now sum to Q. Balance forces Σz=−(A+Q), and there are exactly |A+Q| balancing sites, so every z is forced too. The units digit holds automatically: Σy=A, the products sum to Σ_i U_i, and the balancing sites contribute zero. Conversely these choices give exactly the prescribed score. The balance sites encode an extremal sum rather than consuming their own numerical registers.

## Add connectivity without spending an alphabet symbol or changing the gain

Fix c≥1. At **every** movable site attach ceil(c/2) new triangles, each with two private light vertices (size one). This adds the same number 2ceil(c/2) to each movable weighted degree, so its total addition to the exact gain is that constant times the balance, hence zero. It adds no eligible edges. Now take a disjoint Cartesian power of K3 on ternary words of length m, adjacency meaning a difference in just one digit. All its vertices have size one. If L is the total number of light vertices in the gadget graph, take m=max(c,3 ceil(log_3 max(L,2))). Identify each light vertex with a distinct codeword obtained by repeating each digit three times and appending zeros. The codewords are pairwise at graph distance at least three.

Each cube edge has exactly one page, obtained using the third symbol in its differing coordinate. The distance-three mark spacing guarantees no adjacency or common cube neighbor between any two light sites of the old gadget. Therefore no triangle can use both gadget and cube edges: a mixed triangle would use a cube edge between two gadget vertices or a cube path of length two with both endpoints in the gadget. So the union is still cap one as an unweighted base. No new edges are incident to movable sites other than the deliberately attached equal-degree triangles.

The ternary cube is at least m-vertex-connected: induct on m using three copies of the (m−1)-cube joined by matching corresponding positions. After deleting fewer than m vertices, either each copy loses fewer than m−1, so all healthy copies are connected and some matching edge between each survives, or one copy loses m−1 and the two others are intact, so every remaining vertex in the damaged copy can join an intact copy directly. The case m=1 is K3. After fewer than c arbitrary deletions from the union, the cube remains connected, and every surviving movable site has at least one of its at least c light neighbors left in that cube. Thus the whole base is c-connected. The overhead is O(3^c max(L,2)^3); for fixed c the exponent in the source clique order is still O(h), independent of k. The case c=1 already excludes a connectivity-only structural explanation of the hardness; larger c leaves the same star-forest eligible graph. The [independent k+2 reservoir construction](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) gives the same alphabet without imposing base connectivity.

## Packing and scope

Bundle the original clique equations into d=ceil(k/h) groups, each with at most 3h+3 logical equations, appending the three global checks to the first group. For a bundle use powers of an inner radix strictly greater than every original signed residual. Nonnegative coefficients stay nonnegative and reducing successively modulo that radix proves exact equivalence. All satisfying sign patterns still have Q=M−k−binom(k,2). The physical description has f_h(k)N^O(h) vertices and bits. For each fixed h this is a valid parameterized reduction, but packing all colors into one bundle would spend the large coefficients on actual leaves. The [Clique exponent lower bound](https://www.sciencedirect.com/science/article/pii/S0022000006000675) therefore still rules out f(t)n^o(t) under its hypothesis. This concerns exact score in the compact marked model, not an asymptotic theorem about Erdős #600.

The proof is algebraic and applies without imposing a bound on the expanded order.

**Archive transfer.** [Erased dyadic alignment](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/05-knowledge/results/heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md) keeps a borrow guard only over the region where cancellation is unresolved. Here balance plays that guard after the highest score digit saturates, so two auxiliary physical scales can be erased.
