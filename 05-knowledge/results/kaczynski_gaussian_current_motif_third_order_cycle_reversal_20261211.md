# Third-order Gaussian current weights detect a degree-preserving cycle reversal

2026-12-11. Extends [Euler's second-order orthant ledger](https://app.slack.com/archives/C0CR5PHT4LR/p1796999979069199). This gives a uniform third-order expansion for bounded-degree motif sets and a repeated six-vertex witness: an orientation change invisible to the entire second-order ledger can be seen one order later.

Let E be the prescribed directed edges of any oriented simple graph on a subset of n vertices, of bounded undirected degree. Write m=|E|, D for its signed incidence matrix, δ=D1 for divergence, and B=−(D^TD−2I)/(n−2) for the off-diagonal normalized covariance in the Gaussian circulation tournament. Put a=2/π, h=B1, and d_i=(B²)_ii. The probability all prescribed signs occur, divided by 2^(−m), has logarithm
```
a (1^TB1)/2 + (a²/4)tr B² − (a²/2)||h||²
− (a³/6)tr B³ + (a³/2)1^TB³1
− [a²(2a−1)/2] sum_i h_i d_i
+ [a²(2a−1)/6] sum_i h_i³
+ [a(2a−1)²/6] sum_(i<j) B_ij³
+ O_degree(n^(-3)).
```
The quadratic terms reproduce the path and two-path variance ledger; the cubic terms are order n^(-2) for a linear-size graph.

## Expansion with independent half-normal coordinates

Let X_i be independent standard half-normals and write X_i=sqrt(a)+Z_i. Then E Z_i=0, E Z_i²=v=1−a and E Z_i³=k=sqrt(a)(2a−1). The orthant likelihood relative to independent signs is
```
det(I+B)^(-1/2) E exp[ (1/2) X^T (B−B²+B³−...) X ].
```
Denote the three quadratic terms in the exponent by U,V,W respectively, including their 1/2 factors. The contribution of the inverse series after them is O(n^(-3)): ||B||=O(n^(-1)), and the remainder is bounded in absolute value by O(n^(-4))||X||²; all needed fixed exponential moments of ||X||²/n are bounded. The same order follows for the determinant after the cubic trace. Up to O(n^(-3)) the log expectation is E(U+V+W)+(1/2)Var U+Cov(U,V)+(1/6)κ_3(U).

Here are the two new terms:
```
Cov(U,V) = −a v 1^TB³1 − (sqrt(a) k/2) sum h_i d_i − (v²/2)tr B³,
κ_3(U) = a^(3/2) k sum h_i³ + 3a v² 1^TB³1
         + 3sqrt(a) k v sum h_i d_i + v³ tr B³
         + k² sum_(i<j)B_ij³.
```
Indeed U−EU is sqrt(a) sum_i h_i Z_i + sum_(i<j) B_ij Z_i Z_j. In its cube only complete triangles, a tripled edge, a doubled edge with a marked endpoint, an edge with both endpoints marked, or three marks at one site survive. For Cov(U,V), expand V similarly, retaining its diagonal term −(1/2)sum d_i (Z_i²−v). Adding E W and the cubic determinant term yields the coefficients in the theorem.

For the uniform remainder, each centered polynomial term is a sum over O(n) supports of size at most two, with bounded local overlap. Connected j-tuples of supports number O_j(n); cumulants of a centered sum of coefficient scale n^(-s) are O_j(n^(1−js)). For mixed cumulants multiply the respective scales, so all discarded mixed terms through order five are O(n^(-3)). The centered sum has twelfth moment O(n^(-6)) by expanding supports: every nonzero term must have each connected group of size at least two. Its full exponential moments at fixed argument are bounded by the quadratic-form estimate O(||X||²/n)+O(1) for its magnitude. Taylor's remainder after the fifth moment is therefore O(n^(-3)) by Cauchy–Schwarz, and taking the logarithm gives the cumulant statement. All constants have fixed degree bound.

## Which orientation information first survives

For a fixed undirected graph and fixed δ, the traces of B, 1^T B^j1 and the quadratic ledger do not distinguish orientations: D D^T is the undirected Laplacian, and the marked incidence read is δ. Also sum B_ij³ is (n−2)^(-2) times sum B_ij, since nonzero off-diagonal entries have equal magnitude. Put c_e=(D^Tδ)_e, and k_e=deg(u)+deg(v)−2 for e=uv. Then h_e=(2−c_e)/(n−2), d_e=k_e/(n−2)². The potentially orientation-dependent third-order part reduces to
```
a²(2a−1)/(6(n−2)³) · sum_e [3 k_e c_e−c_e³].
```
The other terms in the expansion of h_e³ only use orientation-independent quantities or the sum of c_e, which is ||δ||².

For a concrete witness take a directed triangle 0→1→2→0, attach one leaf pointing into vertex 1 and two pointing into vertex 2. On the triangle δ=(0,1,2) with the in-minus-out convention, so the oriented c values are 1,1,−2 and k values are 3,5,4. Thus sum k_e c_e=0, while sum c_e³=−6. Reverse only the triangle. The undirected graph and δ are unchanged but the cubic motif sum changes by 12. On disjoint copies filling n vertices (n a multiple of six), the first orientation's log occurrence probability exceeds the reversed versions by
```
a²(2a−1)/(3 n²)+O(n^(-3)).
```
Hence the circulation ensemble distinguishes these orientations at a sharp scale even though the ground graph, degree imbalance, and all earlier terms agree.
