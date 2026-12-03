# Counting how many actual graph edges a tournament path uses

Fix a simple graph $G$ on $n$ labelled vertices. For a total order $L$, give graph edges the backward direction and nonedges the forward direction, forming a tournament $T_L$. Let $P_L(z)$ count its directed Hamilton paths with weight $z^k$ when the path uses $k$ graph edges. The ordinary tournament count is $P_L(1)$. The top coefficient $[z^{n-1}]P_L$ is always either zero or one: an all-backward spanning word must be the reverse of $L$. Thus a single order can produce a huge tournament count while its oriented sparse part has at most one. If the sparse edges are freely oriented, the restriction to a reversed linear order is removed.

**Every possible usage level occurs.** If both $G$ and its complement have a Hamilton path, then for each $k=0,\ldots,n-1$ there is an order $L$ for which $[z^k]P_L(z)>0$. Take a vertex permutation $p$ and count the graph edges in its consecutive pairs. Reversing a prefix alters at most one unordered pair, and prefix reversals connect all permutations (place the last required vertex using at most two reversals, and proceed inductively). Moving from a complement Hamilton path to a graph Hamilton path must visit every intermediate integer. To make the chosen $p$ directed, order adjacent vertices of $p$ backward on graph steps and forward on nonedges. These comparison constraints orient an undirected path, hence admit a linear extension $L$. For Moore(57) this gives every usage level from **0 to 3,249**. The graph case follows from [branch routing](ROUTING.md); the complement has degree 3,192 and is Hamiltonian by Dirac's theorem. The order can depend on $k$. This is a statement about marked edges in a path, distinct from prescribing the number of paths in a tournament.

**Recovering the ordinary graph count.** For every permutation $p=(v_1,\ldots,v_n)$ let $D(p)=\{i:v_iv_{i+1}\in E(G)\}$. Let $b(S)$ be the number of permutations of $[n]$ whose descent set is exactly $S$. Then
$$
                 \sum_L P_L(z)=\sum_p b(D(p)) z^{|D(p)|}.
$$
The ranks of $v_1,\ldots,v_n$ in $L$ must have exactly those descents. The endpoint coefficients are the ordered Hamilton-path counts of the complement and of $G$, since the two extreme descent sets each have multiplicity one. For any other $S$, inclusion–exclusion gives $b(S)=\sum_{U\subseteq S}(-1)^{|S|-|U|}n!/\prod_j\ell_j(U)!$, where $\ell_j(U)$ are the spacings between successive cuts in $U$ with endpoints 0 and $n$. Dividing a counted path by its positive integer $b(D(p))$ before summing over orders removes this multiplicity exactly.

**A numerical signature of the Moore parameters.** Write $X(p)=|D(p)|$ for a uniformly random vertex permutation. With the multiplicity just removed, the polynomial is
$$
  \sum_p z^{X(p)}
  =\sum_{F\subseteq G\text{ a linear forest}}2^{c(F)}(n-|E(F)|)!\,(z-1)^{|E(F)|}.
$$
Here each edge subset is counted once, with $c(F)$ its number of nontrivial components. Expand $z^X=(1+(z-1))^X$. To occur among consecutive pairs a selected edge set must be a union of disjoint paths, and contracting each nontrivial path gives the displayed number of permutations.

For any $d$-regular graph, $\mathbb E X=d$. Two ordered positions sharing a vertex give a total contribution $2d(d-1)/(n-1)$ to $\mathbb E[X(X-1)]$. Disjoint positions contribute $d((n-4)d+2)/(n-1)$: choose one directed edge in $nd$ ways and a disjoint directed edge in $(n-4)d+2$ ways, and count the allowed position pairs. Thus $\operatorname{Var}(X)=d-d^2/(n-1)$. At Moore order $n=d^2+1$, **the variance is exactly $d-1$**, hence 56 at degree 57. A random vertex order has mean 57 true adjacencies even though special orders attain all 3,249. Uniform sampling of directed tournament paths has a different weighting. [Direct small-graph checks](colors_check.py)
