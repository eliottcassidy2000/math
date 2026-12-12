# Noisy quartet cuts: matching capacity and exact star-defect bands

Let $S$ be a set of $a$ edges of $K_n$, regarded as a shore of the comparison graph $L(K_n)$. Put $R=n-2$ and let $T$ be the full comparison boundary size. This adds a per-shore certificate to [Euler's degree-square audit](https://github.com/eliottcassidy2000/math/commit/a37cddae567c1d4fb52d44c56f93f569ce6df614) and the subsequent full-cycles-first refinement. No uniform threshold improvement is claimed.

## Matching capacity

Let $B_S$ be the bipartite graph of comparison edges across the cut, with maximum matching size $\nu$. The crossing edges of any Hamilton cycle have degree at most two and can be split into two matchings by alternating on paths and even circuits. Thus a Hamilton cycle uses at most $2\nu$ crossing edges. Any $c$-vertex cover of $B_S$ certifies a ceiling of $2c$; by König's theorem the smallest such $c$ is $\nu$. A single Hamilton cycle need not attain this ceiling.

In a Hamilton decomposition with $R$ cycles, if $b$ cycles cross a cut at least four times, then $T\le2R+(2\nu-2)b$. For $\nu>1$ one may replace the denominator $2a-2$ in the full-cycles-first audit with $2\nu-2$, keeping the same conditional cover argument.

**Clique case.** If $S=\binom X2$, $|X|=x$, its only nonisolated exterior vertices are the $x(n-x)$ underlying edges from $X$ to its complement. The cross comparison graph is biregular, of degrees $2(n-x)$ and $x-1$ respectively. Counting the edges from subsets of the smaller part proves Hall's condition. Hence $\nu=\min\{\binom x2,x(n-x)\}$ and $T=x(x-1)(n-x)$. For $x/n\to1/\sqrt2$, the generic denominator certifies $(1-1/\sqrt2+o(1))n$ hitting cycles; the matching certificate gives $(1/(2\sqrt2)+o(1))n$. Complementing a shore changes neither invariant.

**Stability.** Changing at most $r$ comparison vertices changes a cycle's cut size by at most $2r$ and the full boundary by at most $2(n-2)r$. Thus $2[x(n-x)+r]$ remains a certified ceiling within Hamming distance $r$ of a clique shore or its complement. An $o(n^2)$-tube about the near-half clique shores inherits the stronger asymptotic hitting-cycle bound. The remaining task for a threshold improvement is to control the other near-half shores.

### Exact computation from the degree sequence

In fact no matching search is needed. Write the degrees of the underlying shore in descending order as $d_1,\dots,d_n$. Then
$\nu=a+\min_{0\le x\le n}\left[x(n-x)+\binom x2-\sum_{i=1}^x d_i\right].$

An independent set in the bipartite crossing graph consists of shore edges and exterior edges whose underlying label supports are disjoint. Consequently the maximum independent set is obtained by choosing a label set $X$ and taking all shore edges inside $X$ and all exterior edges inside $X^c$. Its complementary vertex cover has size $x(n-x)+e_{S^c}(X)+e_S(X^c)$, since all underlying edges between $X$ and $X^c$ are omitted. Substitute $e_{S^c}(X)=\binom x2-e_S(X)$ and $e_S(X^c)=a-\sum_{v\in X}d_v+e_S(X)$. The minimum at fixed $x$ is given by the largest $x$ degrees. König's theorem then gives the formula. Independent augmenting-path verification matched all 17,068 labeled smaller shores through six labels, taking both shores in a tie. This puts the entire two-invariant audit in a single degree profile: one quadratic moment for $T$, and one prefix extremum for $\nu$.

## Sparse degree-constrained profile

Write $D(S)$ for the number of unordered disjoint pairs of edges of the underlying $a$-edge graph. Then $T=a(2n-3-a)+2D(S)$. For a vertex $v$ of degree $h$, write $F$ for the edges avoiding $v$, and $k=|F|=a-h$. The exact correction is

$$D(S)=k(h-2)+\sum_{f\in F}|f\setminus N(v)|+D(F).$$

The sum counts missing endpoints of peripheral edges and the final term counts peripheral disjoint pairs. For $k\ge1$, $a\ge4k+3$, $n\ge a-k+1$, the minimum boundary under the cap $\Delta(S)\le a-k$ is

$$a(2n-3-a)+2k(a-k-2).$$

Indeed, set $h=\Delta(S)$. If $h\le k+2$, at most $a(h-1)$ pairs are adjacent, so $D(S)\ge a(a-2k-3)/2\ge ak>k(a-k-2)$. For $k+2<h\le a-k$, the concave quadratic $(a-h)(h-2)$ is strictly above $k(a-k-2)$ except at $h=a-k$ (the other equal endpoint is $k+2$). At $h=a-k$ equality requires all peripheral edges to lie among the hub's neighbors and be pairwise intersecting. They form a star, or a triangle if $k=3$. To check the classification, start from two incident edges: an edge missing their common vertex must close the triangle, after which no fourth edge is possible. There is enough room to build either allowed type and the hub is unique.

The labeled extremal count is $n\binom{n-1}h$ times $\binom h2$ for $k=1$ or $h\binom{h-1}k+\mathbf1_{k=3}\binom h3$ for $k\ge2$. For example, exhaustive enumeration over the $2^{21}$ labeled shores of $K_7$ found 105 seven-edge nonstars at the second cut level, all with $D=4$ (boundary 36), as predicted. More generally with one peripheral edge and $u=n-1-h$, the three corrections $0,1,2$ above $D=h-2$ occur with counts $\binom h2,hu,\binom u2$ per choice of hub and neighbor set.

Related: [Ahlswede–Katona](https://real.mtak.hu/21103/1/paper_37.pdf) on unconstrained degree squares; [Das–Gan–Sudakov](https://arxiv.org/abs/1305.6715) on disjoint pairs in set systems.
