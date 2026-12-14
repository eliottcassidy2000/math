# Exact compact-lift score is W[1]-hard on eligible paths, with k+1 sizes

The [linear-size star reduction](https://github.com/eliottcassidy2000/math/blob/17db613265c075264f14d3337a654562c1166496/research/erdos600_exact_score_fiber_alphabet_w1_hard_linear_clique_reduction_20261214.md) makes exact balanced resizing W[1]-hard in the number of fiber sizes. [Color packing](https://github.com/eliottcassidy2000/math/blob/c680a864f15a73c479705b9ddebb78a2d426115a/research/erdos600_exact_score_alphabet_one_register_per_color_20261214.md) and [isolated balance sites](https://github.com/eliottcassidy2000/math/blob/94aa0b9291f0b477ffc3f0dea2913f5da723815a/research/ramanujan_erdos600_star_forest_exact_score_k_plus_two_alphabet_20261214.md) lower the size count for stars.

**Result.** A parsimonious reduction from multicolored \(k\)-Clique needs only \(k+1\) physical sizes. All physical sizes can be powers of two. The base may be connected and have maximum degree **four**, while the eligible graph is a union of **nontrivial paths**, each on an even number of vertices. Thus unbounded eligible degree is not the source of hardness. This concerns a remote exact score in compact lifts, not threshold optimization or the unrestricted Erdős #600 gap.

## The logical registers

Use the cited method with *binary* choices, now writing \(u_j=(1-s_j)/2\in\{0,1\}\), \(s_j\in\{-1,1\}\), for each candidate vertex and edge. The per-color vertex count, incidence count, and nonnegative first and second endpoint moments are unchanged in the \(u\) variables. Their zero variance forces every selected edge onto the chosen endpoints. The global color-pair digit check then requires exactly one selected edge per pair (ternary still works). Multiplying the equations by two when converting to \(s\) keeps all coefficients nonnegative integers. Pack the four checks per color and the single global check in a bounded bundle as in the cited method.

We obtain \(d=k\) equations \(\sum_j a_{ij}s_j=T_i\) with \(a_{ij}\ge0\), each of magnitude \(f(k)N^{O(1)}\), and a known sign sum \(Q=\sum_j s_j=M-2(k+\binom{k}{2})\) in every solution, where \(M\) is the number of decision signs. The proof below needs only that abstract input and the known sign sum. Put \(X=2\sum_i T_i+2Q\), which is even. We use only \(d\) score registers and the original balance condition.

## One path per decision, with the balance reservoir also made of paths

Take a physical radix \(B\) which is a sufficiently large power of two, and define \(\lambda_i=B^i\) for \(1\le i\le d\). For decision \(j\) make a path with exactly \(2a_{ij}\) interior vertices of size \(\lambda_i\) and two endpoints of size \(\lambda_1\). Add an auxiliary reservoir of \(R=|X|/2\) two-vertex paths, both vertices of each of size \(\lambda_1\). Complete each path edge to a base triangle with one private immovable size-one page. All path vertices are movable, and every path already has at least one edge and an even number of vertices. Every base edge has exactly one page. In the independent-fiber lift the number of pages of a lifted edge is its base page's fiber size, so every balanced unit resizing leaves each fiber nonempty and raises the original global cap by at most one.

For signs \(x_v\in\{-1,0,1\}\), let \(H_i(x)\) count the signs across oriented path edges whose other endpoint has size \(\lambda_i\); concretely it is \(\sum_{uv\in E_P}(\mathbf1_{\lambda(v)=\lambda_i}x_u+\mathbf1_{\lambda(u)=\lambda_i}x_v)\). Write \(L=|E_P|\) for the total number of path edges. The product term is \(J(x)=\sum_{uv\in E_P}x_u x_v\). The exact edge gain is
\[
\sum_i B^i H_i(x)+\left(\sum_i H_i(x)+J(x)\right).
\]
Indeed each private size-one page contributes the endpoint signs of that edge once in the linear term, precisely the sum of its two high-register charges. This is why powers of two work without any independently forced terminal signs.

Set the target high digits to
\[
h_1=4T_1+2Q-X,\qquad h_i=4T_i\quad (i\ge2),
\]
and its low digit to \(\sum_i h_i+L\). Choose \(B\) larger than every possible absolute digit discrepancy (a power of two above \(10(1+\text{base order}+\sum_i|h_i|)\) suffices). Equality of the physical gain forces equality digit by digit, reducing modulo \(B\) and dividing successively. Having fixed \(H_i(x)=h_i\), the low equality gives \(J(x)=L\); every path edge has product one, so all signs on each path are equal and nonzero.

Write \(s_j\) for the decision-path signs, \(q=\sum_j s_j\), \(A_i=\sum_j a_{ij}s_j\), and \(z\) for the sum of the auxiliary-path signs. Counting how often an interior or endpoint vertex is seen on an oriented path edge gives
\[
H_i=4A_i\ (i\ge2),\qquad H_1=4A_1+2q+2z,\qquad
\text{balance}=2\sum_i A_i+2q+2z.
\]
For \(i\ge2\) we get \(A_i=T_i\). Subtracting zero balance from the first digit now gives \(A_1=T_1\): on either side it leaves \(2A_1-2\sum_{i\ge2}A_i\) or the matching expression in \(T\). Consequently the recovered decisions solve the logical registers, which imply \(q=Q\). Balance then forces \(2z=-X\). Since there are exactly \(|X|/2\) auxiliary paths, this is extremal and fixes each auxiliary sign uniquely (with no auxiliaries when \(X=0\)). Conversely a register solution lifts by taking these constant signs, and reaches the gain and balance. This proves parsimony. The explicit repeated sites still number \(f(k)N^{O(1)}\) and the radix has polynomial bit length.

## Make the base connected without adding a size

In each component choose one of its immovable size-one sites and adjoin a triangle of two new size-one sites at it. Use the two new sites as left and right ports. Arrange all components in a chain: connect each right port to its successor's left port, completing that edge with a new private size-one page. The chain creates no other triangle, touches no movable vertex, and does not change its weighted degree. Each port is used at most once. The old private pages, chain ports and path-interior vertices have degree at most four, and the eligible graph has not changed.

Only size one and the \(d=k\) register sizes appear. With grouping of any fixed number \(h\) of colors instead, the same translation uses \(\lceil k/h\rceil+1\) sizes and description length \(f(k,h)N^{O(h)}\). Both consequences apply to exact equality; they do not contradict cumulative approximation.

The [adaptive pivot atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/adaptive-pivot-charging/README.md) distinguishes a forced marked move from parallel independent choices. Here the new design puts the *coherence* test in the unweighted product digit, and the information in high registers, so the layout can be a path. The first-digit endpoint contribution is separated from its interior contribution by balance, while the other registers need no endpoints at all.
