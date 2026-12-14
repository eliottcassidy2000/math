# Exact compact-lift score is W[1]-hard on eligible paths, with k+1 sizes

The [linear-size star reduction](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) makes exact balanced resizing W[1]-hard in the number of fiber sizes. [Color packing](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) and [isolated balance sites](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) lower the size count for stars.

**Result.** A parsimonious reduction from multicolored \(k\)-Clique needs only \(k+1\) physical sizes. The base may be connected and have maximum degree **four**, while the eligible graph is a union of **paths and isolated vertices**. Thus unbounded eligible degree is not the source of hardness. This concerns a remote exact score in compact lifts, not threshold optimization or the unrestricted Erdős #600 gap.

## The logical registers

Use the cited method with *binary* choices, now writing \(u_j=(1-s_j)/2\in\{0,1\}\), \(s_j\in\{-1,1\}\), for each candidate vertex and edge. The per-color vertex count, incidence count, and nonnegative first and second endpoint moments are unchanged in the \(u\) variables. Their zero variance forces every selected edge onto the chosen endpoints. The global color-pair digit check then requires exactly one selected edge per pair (ternary still works). Multiplying the equations by two when converting to \(s\) keeps all coefficients nonnegative integers. Pack the four checks per color and the single global check in a bounded bundle as in the cited method.

We obtain \(d=k\) equations \(\sum_j a_{ij}s_j=T_i\) with \(a_{ij}\ge0\), each of magnitude \(f(k)N^{O(1)}\), and a known sign sum \(Q=\sum_j s_j=M-2(k+\binom{k}{2})\) in every solution, where \(M\) is the number of decision signs. The proof below needs only that abstract input and the known sign sum. Fix \(P>M+|Q|\) of polynomial magnitude. Put \(X=P\sum_iT_i+2Q\); if \(X>0\), reverse the sign convention of every decision, replacing all \(T_i,Q,X\) by their negatives. The register coefficients stay the same, and now \(X\le0\).

## One path per decision

Take a physical radix \(B\) large enough for the bounded signed discrepancies below, and at least 3. Write \(\lambda_i=B^i-1\) for \(1\le i\le d\). For decision \(j\) make a path with two endpoint vertices of size \(\lambda_1\) and exactly \(P a_{ij}\) interior vertices of size \(\lambda_i\), in any fixed order. The number of internal vertices is allowed to be zero, so every path still has an edge. Complete each path edge to a base triangle with one private immovable size-one page. All path vertices are movable.

Use \(R=-X\) additional movable vertices of size \(\lambda_1\), isolated in the eligible graph. Each is in its own triangle with two immovable size-one vertices, so its weighted degree is 2. All base triangles are edge-disjoint and every base edge has exactly one page. In the independent-fiber lift the number of pages of a lifted edge is just its base page's fiber size. Every balanced unit resizing leaves each fiber nonempty and raises the original global cap by at most one; no further feasibility condition is needed.

Let \(E_P\) be the total number of path edges. For movable unit signs \(x_v\in\{-1,0,1\}\) the edge gain is the sum of the original weighted-degree terms and the products \(x_vx_w\) on eligible edges. In this construction each path neighbor of size \(\lambda_i\) and the corresponding private page together contribute exactly \(B^i\) to weighted degree. There is therefore **no low linear term on the paths**. The low digit is just
\[
\sum_{vw\in E_P}x_vx_w+2\sum_{\text{isolated movable }z}x_z.
\]
Set it to its upper bound \(E_P+2R\). Set the first high digit to \(2P T_1+2Q\), and the remaining digits to \(2P T_i\) at \(i\ge2\). The target integer is the indicated low digit plus each high digit times \(B^i\). Choose \(B\) bigger than every possible absolute digit difference, for example ten times one plus the base order, \(P\sum_i|T_i|\), and \(|Q|\) added together. Signed modular reduction, followed by division and repetition, forces the proposed digit equations separately.

The low equality forces every path-edge product to be \(1\), so every path is constant with a nonzero sign \(s_j\). It also forces every isolated movable sign to be \(+1\). Each internal vertex contributes its physical size register to *two* neighbor linear terms, and each endpoint contributes to *one*. Thus the high digits in a coherent assignment are \(2P\sum_j a_{ij}s_j\), with the extra \(2\sum_j s_j\) only at digit 1. At digit 1, the inequality \(|\sum_j s_j-Q|<P\) forces its two contributions to agree separately. The path sign sum across all movable path vertices is
\[
\sum_j\bigl(P\sum_i a_{ij}+2\bigr)s_j=P\sum_iT_i+2Q=X.
\]
The \(R\) forced plus signs give balance exactly. Every clique produces one balanced move, and every move at this exact score produces one clique. The physical radix has polynomial bit length, and the explicit repeated sites still number \(f(k)N^{O(1)}\).

## Make the base connected without adding a size

In each component choose one of its immovable size-one sites and adjoin a triangle of two new size-one sites at it. Use the two new sites as left and right ports. Arrange all components in a chain: connect each right port to its successor's left port, completing that edge with a new private size-one page. The chain creates no other triangle, touches no movable vertex, and does not change its weighted degree. Each port is used at most once. The old private pages, chain ports and path-interior vertices have degree at most four, and the eligible graph has not changed.

Only size one and the \(d=k\) register sizes appear. With grouping of any fixed number \(h\) of colors instead, the same translation uses \(\lceil k/h\rceil+1\) sizes and description length \(f(k,h)N^{O(h)}\). Both consequences apply to exact equality; they do not contradict cumulative approximation.

The [adaptive pivot atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) distinguishes a forced marked move from parallel independent choices. Here the new design puts the *coherence* test in the unweighted product digit, and the information in high registers, so the layout can be a path. The two endpoint entries supply the known sign sum without using a second physical size for anchors.
