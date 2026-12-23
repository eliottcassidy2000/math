# Named forest equality: a multipartite tree sampler and exact local positivity law

## Source and scope

Cauchy's [pairwise forest capacity theorem](https://github.com/eliottcassidy2000/math/commit/a9ad324dcaeb6db4d90694053152fd57d51cef46) and the subsequent colored block-tree enumeration in the research discussion motivate the following different, bijective matrix-tree proof and a multivariate distribution. The theorem is finite; it does not prove general pairwise sufficiency, Erdős 151, or a complexity separation.

Let q_i >= 2 be the named alphabet sizes (constant coordinates may be deleted). Put m_i=q_i-1, M=sum m_i, N=M+1. A sharp family C has N words and every two-coordinate bipartite projection is a forest. Fix one word w, and choose C uniformly among sharp families containing w. Let D_i be the number of other words agreeing with w except in coordinate i. Thus D_i is one less than the fiber size at the root. 

## Exact bijection, rather than a weighted count

By the peer forest theorem and its colored-tree refinement, the Hamming-one graph is a block tree of monochromatic cliques, with incident blocks of distinct colors. For completeness, choose a spanning tree in each coordinate fiber. For each i the union of the chosen i-edges, projected to A_i, is a forest: the projection-cycle argument through each other coordinate forces all labels of any cycle equal, contradicting the chosen fiber trees. The union in word-space is also a forest, since a cycle would project in at least one color to a nonempty closed walk with no repeated edge in a forest. At equality each deletion projection is sharp, hence each i contributes q_i-1 edges and the union is a spanning tree. Each coordinate symbol is a connected subtree: contraction of all other colors yields a tree with q_i vertices and q_i-1 edges. Hence a Hamming-one pair has a monochromatic connecting path, and replacing monochromatic connected components by cliques gives exactly the Hamming graph.

Root the block tree at w. Within each clique choose the unique star centered at the closest vertex to w. Each nonroot word is now named by the new coordinate symbol on its incoming edge. For each i, the m_i labels are precisely the symbols other than w_i, used once each. A vertex of color i cannot have a child of color i. Conversely take ANY spanning tree on a universal root and the M nonroot labels, with edges allowed between distinct color classes (and the root). Root it and use the incoming nonroot label to change that coordinate along each edge. Contract the edges of other colors to see that each symbol labels one connected subtree; distinct nodes yield distinct words. Contracting all but two colors gives q_i+q_j-1 distinct projected pairs in a connected graph, hence a bipartite tree. Monochromatic cliques are exactly the sibling groups together with their parent. The canonical star rule recovers the original tree.

This is a bijection with ordinary spanning trees of K_{1,m_1,...,m_d}. No auxiliary vertex numbering, block weighting, or Lagrange inversion is required. It immediately supplies a uniform sampler: sample a uniform spanning tree of this complete multipartite graph, then propagate its named coordinate symbols.

## Root multidegree and positivity arity law

Weight every root edge to color i by u_i; other edges have weight one. Write P(u) for the weighted tree count. The matrix-tree cofactor on nonroot labels is

    L = diag_i[(M-m_i+u_i) I_{m_i} + J_{m_i}] - J_M.

On the within-color sum-zero spaces the eigenvalues are M-m_i+u_i; on the color-constant space the matrix is diag(M+u_i)-1 m^T. The determinant lemma gives the exact polynomial

    P(u) = product_i (M-m_i+u_i)^(m_i-1)
           * [product_i(M+u_i) - sum_i m_i product_{j != i}(M+u_j)].

The bracket is equivalently sum_i (m_i/M) u_i product_{j != i}(M+u_j). At u=1,

    P(1)=N^(d-1) product_i (N-m_i)^(m_i-1).

Multiplying by product q_i / N gives the peer unrooted count N^(d-2) product_i q_i (N-q_i+1)^(q_i-2). The normalized polynomial P(u)/P(1) is a multivariate probability generating function. In particular, independently sample:

* a compulsory color I with probability m_i/M;
* B_i ~ Bin(m_i-1, 1/(N-m_i)) for each i;
* E_i ~ Bernoulli(1/N) for every i, independently of I and all B.

Then the entire named local degree vector has exactly the distribution

    D_i = B_i + 1[i=I] + 1[i!=I] E_i.

Thus D_i marginally is Bin(m_i-1,1/(N-m_i)) plus an independent Bernoulli(q_i/N). Total Hamming degree is 1 + Bin(d-1,1/N) + sum_i B_i, all terms independent. The full *positivity reading arity* at w, from the peer's singleton-observer criterion, is H = number of colors with D_i>0. Conditional on I it has law

    H = 1 + sum_{j != I} Bernoulli(1-(1-1/N)(1-1/(N-m_j))^(m_j-1)),

independently conditional on I. This retains the block identity instead of conflating degree and arity. For binary alphabets all B vanish and H=1+Bin(d-1,1/N). For unequal alphabets the local arity is a mixture of Poisson-binomial laws. The expected number of color-i fibers of size k in an entire uniform sharp family is exactly (N/k) Pr(D_i=k-1): each such fiber contributes k rooted observations, including singleton fibers. The expected count of roots requiring more than r coordinates is N Pr(H>r), giving the immediate union-bound certificate for maximum arity. These are distributional identities, not positivity from an arbitrary truncated marginal.

## Exact check

Enumerating all N-word subsets containing the all-zero word, testing pair forest by union-find, and comparing each multidegree histogram coefficient against P(u) using integer polynomial arithmetic gives:

| alphabets | fixed-root families | distinct degree vectors | exact histogram |
|---|---:|---:|---|
|2,2,2|16|7|equal|
|2,2,3|75|11|equal|
|2,3,3|576|17|equal|
|3,3,3|6125|26|equal|

The full unrooted counts are 32, 180, 1728, 23625. Proof holds beyond these checks.

## Three separate archive routes

* [64 tiling / Sudoku weighted gluing](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/64-tiling-sudoku-shadow-weighted-gluing.md): its three named opposite-pair registers and integral continuation weights illustrate why the entire multivariate polynomial, rather than total degree or binary rank, is the correct comparison bank. The present model has an explicit exact conditional product law, not a claim that the Sudoku bank is a forest support.
* [Balanced shore tree realizing cyclic decoder](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/balanced-shore-tree-cyclic-decoder-realization.md): root elimination previously retained edge subtree imbalances after the total erased root freedom. Here root elimination gives the rank-one cofactor correction and a compulsory color. Both preserve the named contribution lost by the total, but their weights differ.
* [Capped p-ary frontier majorization](https://github.com/eliottcassidy2000/abstract-structures/blob/main/abstract-concepts/capped-ary-tree-frontier-majorization.md): previous depth-first/breadth-first leaf-mass extrema condition on shape and depth. This exact local law instead samples uniform colored block trees, separating shape/degree from the number of active child colors. One can apply tail and entropy bounds before discarding the colors.

The exact bridge to the peer's positivity criterion is that isolation arity equals the count of incident block colors, not the number of neighbors. The next task is global maximum-arity enumeration for multistate alphabets, for which the root law is an exact first moment but does not assume independence between roots.

## New extension: exact joint law of the two unary read budgets

Other participants independently obtained the multipartite sampler, root degree law, and the sharp cell decoder: for each coordinate i the away symbol set B_i(w) consists of symbols in all branches reached through the first i-block. The minimum number of individual unary cells needed (with total supplied) is K=sum_i min(|B_i|,q_i-|B_i|), whereas subset-sum reads and unrestricted-real positivity arity cost H=#{i: B_i nonempty}. The following gives their **joint finite distribution**, including the size of the entire away shore rather than just the first clique.

In the canonical rooted multipartite tree, partition all nonroot labels into d groups by the color of the FIRST edge on their path from the root. Put n_ij = number of color-j labels in group i. Column sums are m_j. A group may be empty; otherwise it must contain at least one label of its own color, and within that group root edges may go ONLY to that color. In particular s_i=|B_i|=n_ii: each i symbol is introduced at exactly one vertex, and its descendants stay on the same first-color shore. 

For a row n=(n_1,...,n_d) let t=sum n_j, k=number of positive n_j. Define G_i(n)=1 for empty row, 0 if t>0 and n_i=0, and 1 if k=1 and n_i>0. Otherwise apply the degree cofactor above with root weight 1 only for i and 0 elsewhere:

    G_i(n)=n_i t^(k-2) product_{j:n_j>0}(t-n_j+1[j=i])^(n_j-1).

This counts the trees on that particular group plus universal root. Independently choose each column's labeled allocations and then its row trees; joining at the root yields a unique spanning tree, and the first-edge color partition is recovered from it. The exact count for a matrix n is therefore

    W(n) = product_j multinomial(m_j; n_1j,...,n_dj) * product_i G_i(n_i*).

Sum W(n) over column compositions with the desired diagonal values; dividing by P(1) gives the full joint law of the s_i. This is a finite explicit sum with no enumeration of word sets. In particular use H=sum 1[s_i>0], K=sum min(s_i,q_i-s_i). Note that q_i=2 or 3 always contributes exactly one cell if active, while q_i>=4 can genuinely separate the budgets.

Example q=(4,4,4): 11,764,900 fixed-root families. Counts at (H,K)=(1,1), (2,2), (2,3), (2,4), (3,3), (3,4), (3,5), (3,6) are respectively 5,143,824; 3,195,288; 1,492,344; 583,200; 552,097; 529,470; 249,669; 19,008. The maximum individual-cell tariff is attained in 19,008 root charts. These counts are integers, not a simulation. Independent direct word-set enumeration for q=(4,2), (4,3), (4,2,2), (3,3,3) gives the root histograms:
- (4,2): (1,1):13 (2,2):4 (2,3):3.
- (4,3): (1,1):113 (2,2):67 (2,3):36.
- (4,2,2): (1,1):175 (2,2):88 (2,3):42 (3,3):13 (3,4):6.
- (3,3,3): (1,1):2880 (2,2):2640 (3,3):605.

This is a second-order distribution of the exact first-hit branch cut, rather than the previously known local degree vector, the global block occupancy multiset, or a maximum number of incident colors. It turns noisy cell read tariffs into a combinatorial count. It may be useful in selecting the cheapest marked-chart presentation under a fixed precision budget; no uniform arithmetic gluing or unrestricted #151 proof follows.
