# Exact-score alphabet hardness survives degree four and outerplanarity

**Theorem.** There is a parsimonious reduction from multicolored k-Clique to balanced unit resizing at an exact score in an actual compact lift. The cap-one base is connected, outerplanar and of maximum degree four. The eligible graph consists of even cycles, and the fiber alphabet has at most **k+1** sizes (see the last section; the first construction uses k+2). The output description has size f(k)N^O(1) for N input vertices. Thus this exact-score problem is W[1]-hard in the alphabet size even at bounded degree, and inherits the [Chen–Huang–Kanj–Xia clique exponent obstruction](https://www.cs.lafayette.edu/~gexia/research/jcss72_8.pdf) to f(t)N^o(t) time under the corresponding hypothesis. This is not an unrestricted Erdős #600 lower bound.

Earlier [star-forest hardness](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) stored an input vertex's entire register in its high-degree leaf neighborhood. The [one-register-per-color packing](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) and [k+2 alphabet on stars](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) reduce the alphabet, but retain high-degree stars. Here the score itself forces all vertices of a low-degree cycle to carry the same bit.

## One input register per color

Use binary variables u_j for vertex and cross-color edge candidates. For each color require exactly one chosen vertex and k−1 chosen incident edges. Give candidate vertices in that color distinct labels id(v)≤N. Require the edge endpoints in the color to match the chosen vertex in first and second moments. In moment m=1,2, the coefficients are id(endpoint)^m for incident edges and (k−1)(N^m−id(v)^m) for candidate vertices, with target (k−1)N^m. These are nonnegative. Together with the count equations they make the sum of squared deviations from the chosen label zero. Hence each chosen edge joins two chosen vertices. The resulting simple graph on the k chosen vertices has degree k−1 everywhere, so it is complete; no separate pair register is needed.

Replace bits by x_j=1−2u_j in {−1,+1}. The four signed equations per color pack into one equality with a radix exceeding the absolute discrepancy of any one constituent equation for any sign assignment. The radix and its cube are bounded by f(k)N^O(1); dividing by it successively proves the bundled equivalence. Write the k packed equalities as Σ_j a_(i,j)x_j=T_i, still with nonnegative integer a_(i,j). In every satisfying assignment Q=Σ_j x_j is known: it is the number of candidate variables minus 2(k+binom(k,2)).

## Balanced physical cycles carry the registers

Choose an even L≥4 at least as large as every Σ_i a_(i,j). For each candidate j construct a cycle of L movable vertices. Of these, a_(i,j) have physical size B^i; all others have filler size B^(k+1). If Q≠0, add one all-filler cycle of length |Q|L. All sizes are compact binary integers. For each eligible cycle edge introduce its own private size-one vertex forming a triangle. The eligible graph is precisely the disjoint union of cycles; length at least four prevents an unintended triangle on eligible vertices.

For connectivity, arrange the decorated cycles in a chain. Between consecutive cycles join one unused private page from each and add a new size-one vertex completing that connector edge to a triangle. Use distinct pages on the two sides of an interior cycle. Each added connector triangle meets the old pieces only in its designated pages. The base remains cap one, maximum degree four, and outerplanar: each decorated ring is an outerplanar cycle with one triangle attached along each edge, and the connector triangles join successive pieces at single vertices. Only size-one vertices participate in the connectors, so none changes the score. In the physical blow-up every edge sees the fiber of its one old page; balanced unit resizing retains positive fiber sizes and can raise the old lifted page cap by at most one.

Let E be the number of eligible edges, and s_v the original size of a movable vertex. For unit changes y_v∈{−1,0,+1}, the change in the total number of edges is
[
\sum_{uv\in E(H)}(s_u y_v+s_v y_u+y_u+y_v+y_u y_v).
]
The y_u+y_v terms are the two spokes to the fixed size-one page. They sum to 2Σ_v y_v=0 by balance, since the eligible graph is 2-regular.

Take B>2E. The remaining linear terms are multiples of B. Prescribe a target congruent to E modulo B. Since the sum of the products y_u y_v belongs to [−E,E], the low digit forces equality to E, so every product is +1 and every cycle has a uniform sign ±1. In particular the zero sign has been eliminated without an extra physical size or marked boundary.

For an ordinary cycle with constant sign x_j, the remaining linear score becomes 2x_j times the sum of its vertex sizes. For each physical size B^i let Z_i be the signed number of vertices of that size, including the extra cycle, if any, at the filler level. Then the physical score is E+2Σ_i B^i Z_i. Balance is Σ_i Z_i=0. For i≤k, Z_i is exactly Σ_j a_(i,j)x_j. Prescribe the score
[
E+2\sum_{i=1}^k B^i T_i-2B^{k+1}\sum_{i=1}^k T_i.
]
Choose B also larger than the maximum possible absolute difference between any signed size count and its prescribed value, for example 10(1+E+Σ_i|T_i|). After subtracting the low digit and dividing by two, carry-free decoding forces Z_i=T_i in each nonfiller position and forces the displayed filler count. If Q≠0, balance uniquely forces sign −sgn(Q) on the extra cycle. If Q=0, no extra cycle is needed. Conversely the unique balanced signs from any clique give exactly this score, including the filler count. There are k register sizes, one filler size and the fixed size one.

The number of vertices and the radix bit length satisfy the stated parameterized bound. As a direct local check, exhaustively enumerating ternary signs on cycles of lengths 4 through 8 gives exactly two assignments attaining the edge-product maximum at each length. The global argument also explains why there is no such automatic cancellation on a path: its two endpoint signs are marked separately by the page-spoke contribution.

The [cyclic-core decoder](https://github.com/eliottcassidy2000/math/blob/3e815959510f5f238b974adbcfbd96b3562ff4b7/research/erdos600_unit_resize_cycle_core_treewidth_exact_decoder_20261214.md) treats a pure ring as a small boundary interface. The [dyadic erasure ledger](https://github.com/eliottcassidy2000/math/blob/a0dca28c7bb0eb0104a46f222d5192395a0fcb3d/05-knowledge/results/heraclitus_dyadic_erasure_prime_exponent_cap_zero_sum_digits_20261211.md) keeps the low residue before deleting higher digits. In this lift their combination is exact: the low digit locks a whole spatial wire, while the high digits read its nonlocal multiplicities. This separates graph degree from arithmetic alphabet complexity.

## One fewer physical size: let the wire lengths carry the missing register

The same connected degree-four construction in fact needs only **k+1** sizes, all powers of two. Use k≥2. Take one of the packed equations Σ_j a_(0,j)x_j=T₀ out of the physical alphabet and put it into the balance constraint itself. Choose an integer D greater than |T₀|+Σ_j a_(0,j), and so large that each candidate cycle of length 4(D+a_(0,j)) has room for all the remaining register copies described below. Put P=DQ+T₀, where Q is the known sign sum of a clique witness. If P≠0 give the extra cycle length 4|P| and designate its required sign y*=−sgn(P); otherwise omit it.

For one of the remaining registers, triple all its candidate multiplicities. Give the extra cycle precisely one vertex of that size and all its other vertices the filler size. Its prescribed signed size count is therefore 3T₁+y* (or 3T₁ if the extra cycle is absent). After the same carry-free higher digit read, reducing this count modulo three pins the extra sign uniquely when there is an extra cycle, because +1 and −1 are distinct mod three. It then gives the original T₁. All the other physical registers are read unchanged, with the filler count still forced by balance.

After the low digit has locked every cycle sign, balance, divided by four, is exactly
[
D\left(\sum_j x_j-Q\right)+\sum_j a_{0,j}x_j-T₀=0.
]
The chosen D makes the final residual strictly smaller than D, so both equations hold separately. The converse is again immediate for each clique, with no extra assignment: the one balancing sign is already pinned. The score/digit proof is otherwise unchanged (choose the common radix B to be a sufficiently large power of two). There are now k−1 physical register sizes, one filler size, and size one. Length growth is still f(k)N^O(1), since the missing packed coefficients are explicitly polynomially bounded with fixed exponent.

This is different from the [units-digit construction on stars](https://github.com/eliottcassidy2000/math/blob/7e3a58fd0a425702e21d6c5194eb8faf9a0462f1/research/weil_erdos600_exact_score_dyadic_alphabet_compressed_clique_20261214.md): the ordinary units digit remains entirely devoted to locking the bounded-degree cycles. The displaced register is read from spatial length and balance.
