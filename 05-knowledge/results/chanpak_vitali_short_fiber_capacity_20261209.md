# Short-cycle intervals: a capacity bound, a Ferrers edge calculation, and a Vitali overlap test

**Scope.** The seven-value order-seven fixed-short interval in [the cycle-size ledger](chanpak_odd_cycle_size_fibres_20261209/README.md) is real. The movable twelve-bit seam has an unbounded interval in a fixed *interface*, not in a fixed short-cycle ledger. Here we distinguish these routes and prove a scale obstruction for bounded deletion cores. Chan–Pak remains open.

## A quantitative obstruction to overlapping fixed-short intervals

Call odd cycles of length at least n−2 long in an n-vertex tournament T. Each intersects every other odd cycle, so the [odd-cycle packing expansion](https://arxiv.org/abs/2307.05569) gives

    H(T) = H_short(T) + 2·(long odd-cycle count).

Fix H_short (or more strongly fix the short cycle-type polynomial). Suppose every witness used in this fiber has some vertex v with H(T−v)≤h. The vertex may change with the witness. For any length ℓ, with L=n−1,

    c_ℓ(T) ≤ h [ binom(L,ℓ−1) + binom(L,ℓ)/ℓ ].

Proof: on each ℓ-set containing v, cut an oriented cycle at v. It leaves an ordered Hamiltonian path on the remaining vertices of the set, so at most h such cycles are possible. For each set avoiding v, a Hamiltonian cycle yields ℓ distinct Hamiltonian paths by cutting an arc. Distinct cycles yield disjoint path sets, since the path determines the closing arc. Every induced subgraph of T−v has at most h Hamiltonian paths: use the positive odd-cycle packing formula, where all its packings inject into those of T−v.

Consequently an even-order short fiber has at most 1+hn possible H-values and an odd-order fiber at most 1+h[3+binom(n−1,2)], whether or not the attainable values are contiguous. These bounds permit large common shifts of the intervals; they do not rely on gaps between particular previously constructed centers.

For strong witnesses of count at most X, [Busch's strong floor](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v13i1n3/pdf#page=4) limits orders to 1+3 log_5 X. Thus if J_n short fibers are retained at order n, all with deletion bound h_n, the total number of covered odd integers up to X is at most

    sum_{3≤n≤1+3 log_5 X} J_n · [1+O(h_n n²)].

In particular bounded h and one selected fiber per order cover at most O((log X)^3) values, even with optimally placed centers and arbitrary overlap. The same is true with an additional fixed polylogarithmic loss for polynomially many fibers per order. To cover [X,2X] one needs summed fiber capacity ≫X there. A bounded-deletion method must either supply very many different short fibers or stop fixing the short ledger. A method using only a bounded number of fibers per order would need some h_n ≫ X/(log X)^3 on the scale. This is a discrete packing bound, not a mere failure of a particular inductive choice. It does not bound general tournaments with large deletion counts.

The [twelve-bit seam](session231_overnight_completion_20261109/fibers/SHORT_INTERVALS.md) makes this distinction vivid: its movable fixed-interface bands have 2k width and center asymptotic to a constant times 4096^k. The deletion bound is small: delete its closing root and the remaining ordered spine has H=45. Its contextual interval transport is useful, but a family of separately located bands cannot be called a cover unless there are enough baselines and their *actual integer supports* fit.

## A certified overlap between orders seven and eight

There are literal overlaps, not only near-touches. The known order-seven short fiber c3=12, d33=8 contains all odds 131–143. At order eight a fiber with (c3,c5,d33,d35)=(10,20,9,2) contains the pair 133,135; a second with (9,21,8,3) contains 139,141. Here d35 is the count of vertex-disjoint triangle/pentagon pairs. These are the entire short cycle-type data at order eight; the varying count is c7.

For replay, fix the spanning cycle 0→1→...→n−1→0. List its unused unordered pairs lexicographically from least significant bit upward; a 1 points the pair in the descending direction. Witness codes in increasing path-count order:

| order | odd band | masks |
|---:|---|---|
| 7 | 131–143 | 15934,16213,16215,15894,15669,15958,14430 |
| 8 | 133,135 | 901128,4599 |
| 8 | 139,141 | 135231,1037311 |

Literal directed-path enumeration checks H, and cycles counted once from their least vertex independently check the short profiles. At order eight the two c7 pairs are (14,15) and (17,18). No assertion of maximal intervals or full order-eight enumeration is needed. This is a genuine finite instance of the requested overlap, not an all-orders recurrence.

## One hub: the whole long-cycle read is a boundary calculation

Let T−v be transitive, with word x_1,...,x_L recording neighbors beaten by v. Strongness is exactly x_1=1 and x_L=0. Every cycle goes through v and its remaining vertices appear in increasing order. For each pair i<j with x_i=1 and x_j=0, the (2r+3)-cycle count has contribution binom(j−i−1,2r). The pairs are exactly the occupied cells of the Ferrers inversion diagram (record, for each 1 in order, the number of 0s to its right). Triangle count is the area; higher odd-cycle counts give binomially weighted distance reads, not a new independent geometry.

For even n≥6, a long cycle omits one chain vertex. Set a=1−x_2 and b=x_(L−1). Then c_(n−1)=L−a−b. At fixed H_short there are at most three consecutive odds.

For odd n≥7, c_n=1 and
     
    c_(n−2)=binom(L,2)−(L−2)(a+b)−(a2+b2)+ab,
    a2=1−x_3,     b2=x_(L−2).

A candidate cycle omits two chain vertices. It fails the left endpoint test when it drops vertex 1 and keeps a bad vertex 2 (L−2 choices), or drops the first two and has a bad vertex 3 (one choice). The right obstruction is dual. They overlap only when just the first and last vertices are dropped; add back ab. Thus there are at most nine possible counts per fixed short fiber, arranged in three clusters indexed by a+b. For odd n≥9 these clusters have gaps, so the longest uninterrupted fixed-short interval again contains at most three odds. This is only for the transitive-deletion chart. It explains exactly why the **interior** Ferrers/Zeckendorf rearrangements there cannot widen these particular fibers: the long-cycle read sees only three bits at either boundary.

A broader check when one fixes just triangles, not H_short: with k ones, c_3=sum_i (L−i)x_i−binom(k,2). Pair opposite positions among the free interior bits and condition on which pairs are equal and their values. Unequal pairs preserve k and produce independent fair signs with distinct nonzero absolute coefficients (their pair distances). Typically linearly many pairs are unequal; the exceptional event has exponentially small probability by the binomial tail. The [distinct-coefficient Littlewood–Offord bound](https://arxiv.org/abs/1112.0755) gives uniform concentration O(L^(−3/2)) for a fixed triangle count. Thus even a moving sequence of choices of one c_3 per order supplies only O(2^L/L^(3/2)) candidate words at each order. Since H lies between 1+2^(L−2) and O(2^L) in this chart, only a bounded number of word lengths meet each fixed dyadic target band. That weaker triangle-only restriction also leaves density zero.

## What the Vitali / micro-macro analogy must retain

There are two distinct uses of Vitali in the archive. The [Vitali atom](../../07-reflections/the-vitali-atom.md) concerns choosing representatives; selection alone supplies no realized interval. A covering argument needs actual intervals, not hulls of sparse supports. For example, fix B>1 and finitely many interval families indexed by k, with (odd-lattice) endpoints a_j B^k+o(B^k), b_j B^k+o(B^k). If the open intervals (a_j,b_j) cover the normalized cell [1,B], and each original interval really contains every intervening odd count, then the open cover has a positive uniform margin by compactness. The o(B^k) errors can no longer expose an odd target in [B^k,B^(k+1)] for large k. Merely touching normalized endpoints is not sufficient: then the exact absolute gap across the seam must be at most two. An inclusion test can also use packets centered in a neighboring cell after rescaling their a_j,b_j. For one packet per scale the strict test is aB<b. The capacity bound above says how much real support must be available before a covering or selection theorem could help.

A more powerful micro-to-macro move would preserve an actual family of marked interfaces and realize all three children 3m−2,3m,3m+2 from a parent m in that family. For successive odd parents the children are disjoint odd intervals that abut: the final child of m is 3m+2 and the first of m+2 is 3m+4. Given a proved seed band [M,3M−4] of odd marked counts (for odd M≥3), strong induction then gives every odd marked count at least M. A cyclic triangle block supplies 3m with no endpoint condition in the ordinary product, but this alone does not preserve a strong marked interface, and it gives neither outer child. Nothing here proves the required ternary move.

Square-sum provides a real comparison: [Gerbicz's construction, formalized in Lean](https://github.com/o11k/numberphile-squre-sum-proof) propagates a marked class with children 49n+24 through 49n+72. The next parent's first child is 49n+73. The post-transient theorem uses that exact interface and coverage check, not just the self-similar look of the triangular board of indices (i,j). Square-sum edges occupy square anti-diagonals of that board; tournament hub cycles read inversion cells of a Ferrers diagram. The [32-site microcosm](microcosm_squaresum32_metagraph_selector_20261116/SELECTOR.md) and [Zeckendorf rail calculation](chanpak_ternary_square_rails_crt_selector_20261209.md) provide finite matching addresses and disjoint contact words, not a physical suffix rule for all targets. The pointed empty configuration is the common unit in the field-with-one-element analogy; it adds no missing port or absolute interval. The exact ternary test is an actionable comparison, not a claim these are the same two-dimensional object or that the larger problem's finite transient is already known.
