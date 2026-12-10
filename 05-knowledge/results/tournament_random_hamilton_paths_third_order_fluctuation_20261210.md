# The third Hamilton-path fluctuation: score Hermite terms and three connected trees

The [two-order tournament fluctuation theorem](tournament_switch_walsh_path_forests_and_score_fluctuations_20261210.md) gives the score term and its centered square. At the next scale there is an independent continuous contribution from connected five-vertex shapes. We compute its distribution and separate the part readable from the score fourth moment.

Write \(Y=H(A)/(n!/2^{n-1})\), \(Q=1-\|A\mathbf1\|^2/(n(n-1))\) for a uniform random tournament. Then, jointly with \(\sqrt n Q\),
\[
 n^{3/2}\{Y-1-Q-(Q^2-\mathbb E Q^2)/2\}
 \ \Rightarrow\ Z^3/6+Z+G,
 \quad Z\sim N(0,2),\quad G\sim N(0,16),
\]
where \(G\) is independent of \(Z\). The \(Z^3/6+Z\) term can be read directly from \(Q\) at this scale. The Gaussian consists of three independent signed tree-count limits.

## Exact overlap types at the relevant scale

Let \(L\) be the sum of signed length-two paths, each counted unoriented, so \(Q=aL\) with \(a=2/(n)_2\). Let \(D_j\) sum products over unordered packs of \(j\) vertex-disjoint length-two paths. Let \(P,S,F\) denote, respectively, the signed sums of the length-four path, the four-edge star, and the fork with degrees \(3,2,1,1,1\). Each underlying tree is counted once. The path sign is its even ordered edge product; the star sign is the product of the four signs from its center; the fork sign is the product of the two length-two signs obtained by pairing the two short arms, and pairing the extension arm with the remaining edge at the branch vertex.

The Walsh path-forest expansion gives
\[
 Y =1+aL+\frac{4D_2+2P}{(n)_4}
                +\frac{8D_3}{(n)_6}+O_{L^2}(n^{-2}).
\]
Indeed the exact orthogonal-group squared norms in the preceding note are \(O(n^{k-2j})\) at fixed total half-length \(j\) and \(k\) components. At \(j=3\) the two groups with \(k\le2\) are \(O(n^{-4})\) or smaller. The same geometric tail bound there gives \(O(n^{-4})\) from \(j\ge4\).

For a pair of length-two paths, the identical pairs give the constant \(\mathbb E L^2/2\) in \(L^2/2\). Disjoint pairs give \(D_2\). If two paths share exactly one vertex and no edge, their union is a length-four path, a fork, or a star. The first two have unique decomposition; the star has three with the same sign. If they share an edge, the surviving two edges either are disjoint (the four possible joining edges have cancelling signs) or give a length-two path. In the latter case there are \(n-3\) choices of the cancelled edge through its center, each contributing the negative of its sign, and one closing its triangle, contributing the positive sign. The only unlisted products have four distinct edges on at most four vertices, and each edge monomial has bounded multiplicity. Hence
\[
 L^2/2-\mathbb E L^2/2
   =D_2+P+3S+F-(n-4)L+O_{L^2}(n^2).
\]
The \(D_2\) coefficient discrepancy between the two displays after multiplication by \(a^2\) is \(O_{L^2}(n^{-2})\). Thus the scaled third residual is, up to \(o_{L^2}(1)\),
\[
 \frac{8D_3}{n^{9/2}}+\frac{4L}{n^{3/2}}
             -\frac{2P+12S+4F}{n^{5/2}}.
\]

## Gaussian and Wick limits

For the four distinct connected tree shapes (the length-two path and the three five-vertex shapes), use the graph-factor moment argument, of the type in [Janson's orthogonal decompositions](https://doi.org/10.1090/memo/0534). A product of signed edge monomials has zero expectation unless every edge is used at least twice. For a list of trees with vertex counts \(v_i\), the union then has at most \(\sum_i(v_i-1)/2\) edges, and at most half as many connected components as there are trees, since a singleton component cannot survive. Consequently it has at most \(\sum_i v_i/2\) vertices, with equality only for disjoint pairs of identical trees. This gives the Gaussian mixed moments, with independence across distinct shapes and variance \(1/|\operatorname{Aut}|\) for each normalized tree sum. The label-dependent signs do not affect identical pairs. In particular \(2L/n^{3/2}\Rightarrow Z\), independently of \(P/n^{5/2},S/n^{5/2},F/n^{5/2}\), whose variances are \(1/2,1/24,1/2\).

For the disconnected cubic,
\[
 L^3=6D_3+(3J-2)L+O_{L^2}(n^4),
 \qquad J=3\binom n3.
\]
Indeed repeated identical paths contribute \((3J-2)L\) exactly, and distinct intersecting triples have the claimed norm bound: in their second moment the leading nine-vertex configurations are pairings of identical paths, with any two different path shapes in the list occupying disjoint vertex sets. Two distinct paths sharing a vertex exclude that equality case, so use at most eight vertices. Thus the normalized \(8D_3/n^{9/2}\) gives \((Z^3-6Z)/6\), the third Wick polynomial with variance parameter 2. Adding \(4L/n^{3/2}\) gives \(Z^3/6+Z\). The independent three-tree Gaussian variance is \(4/2+144/24+16/2=16\).

## What one more score statistic reads

The star sum is exactly the sum over vertices of the fourth elementary symmetric polynomial of their outgoing row signs. If \(m=n-1\) and \(s_i=(A\mathbf1)_i\), Newton's identities give
\[
 S=\frac1{24}\sum_i\{s_i^4-(6m-8)s_i^2+3m(m-2)\}.
\]
So after additionally subtracting \(Q^3/6+Q/n-12S/n^4\) from the unscaled residual, the \(n^{3/2}\)-scaled remainder converges to \(N(0,10)\), jointly independent of the limiting second- and fourth-score aggregates \((\sqrt n Q,S/n^{5/2})\). No assertion of independence from the *entire* exact score vector is required. This is a concrete distinction between the connected path/fork observables and the part already readable from score moments.
