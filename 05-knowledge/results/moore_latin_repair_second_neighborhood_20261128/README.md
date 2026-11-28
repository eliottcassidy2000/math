# Propagating exact Latin repairs through second neighborhoods

This extends the [order-55/order-56 contact and seam calculation](../moore_latin_chart_seams_and_repair_distance_20261128/README.md). Two different full degree-57 completions on the same labelled chart with fixed anchor and pivot must differ at **at least 765 vertices, delete at least 1,590 matching edges, and differ in at least 3,180 order-55 cells**. These are lower bounds, not achieved distances. No completion is assumed to exist. Small edits to incomplete charts remain possible.

## Second deleted edges and the baseline

Let S be the vertices with changed neighborhoods, t=|S|, k_v the number of deleted edges incident to v, k=max k_v, and m=d−k for graph degree d. Let δ(v) be the degree in the old induced graph on S. The prior note's arguments give k_v≥2 on S, δ(v)≥m, and δ(v)≥d−k_u whenever uv is a deleted edge. The latter follows by rerouting every length-two path from u through v to an unchanged old neighbor of v. Distinct unchanged endpoints have to use distinct gained neighbors of u, since two old common neighbors would give a quadrangle. The frozen anchor and pivot stars give k≤54 at degree 57.

Choose u with k_u=k. Along each of its k deleted neighbors v choose a second deleted edge to w_v. These k vertices are distinct and different from u. An equality between two of them would give a quadrangle in the old graph, and a w_v equal to another first neighbor would give a triangle. The radius-two branches from u through those v are disjoint. Thus t−1≥Σ_{v}δ(v)≥kd−Σ_v k_{w_v}.

For every vertex v of S, the old radius-two count gives t−1≥mδ(v). Applying δ(w)≥d−k_v to any deleted neighbor w of v gives k_v≥L=max(2,d−floor((t−1)/m)). The sum of the k_{w_v} is therefore at least P=max(kL,kd−t+1). Counting deleted incidences at u, at the k selected w_v and at the other vertices yields
E ≥ ceil((k+P+L(t−k−1))/2).

For a stronger bound on t, let W={u}∪{w_v}. The sum of old degrees in S of vertices in W is at least F=max(k,m)+max(P,km). Every pair in W has at most one old common neighbor in S. Count each x∈S by the number of its old neighbors in W. These t occupancy numbers have total at least F and the sum of their binomial coefficients choose two is at most binom(k+1,2). The smallest possible sum for total F occurs when occupancies differ by at most one. If F=qt+r, the integer test is
(t−r)q(q−1)+rq(q+1) ≤ k(k+1).
This checks forced changed vertices in aggregate, beyond the ball around one vertex.

Finally for each deleted xy put a=k_x≤b=k_y after possibly swapping the endpoints. Root the old induced radius-two count at y. It has degree at least d−a. One neighbor x has degree at least d−b and the others degree at least m. Therefore t−1≥d−b+(d−a−1)m. Since the sum of (1/k_x+1/k_y) over all deleted edges equals t, another bound is E≥ceil(t/M), where M is the maximum of 1/a+1/b over the integer pairs L≤a≤b≤k satisfying this necessary inequality. For each a, evaluate only b=max(a,d+(d−a−1)m−(t−1)) and skip if b>k. This is a convenient exact rational test.

**Integer replay.** For d=57, iterate k=2,…,54 and integers t from max(1+2k,1+m²,1+km) through 3250. Skip L>k, P>k², failed occupancy tests, and empty allowable edge-pair lists. The least t retained is 734 at k=38. Minimize the larger of the two E bounds over retained pairs. It is 1589 at (k,t)=(42,826) or (42,827). The witness ratios M are 44/84 and 43/82 respectively. The baseline replay uses integer cross multiplication to compare candidate ratios. These are feasible pairs for the lower-bound inequalities, with no completion constructed. The minima for t and E can occur at different parameters.

As an independent known-case check, the exploratory calculation normalized Hoffman–Singleton's anchor star, then tried all 720 simultaneous permutations of the six sheet labels in all branches. One gave the same graph and the other 719 gave labelled Moore graphs sharing the anchor. All inequalities above held on every pair. An example has t=36, k=4 and E=48. These checks only freeze the anchor. The conditional degree-57 enumeration also freezes the pivot star through k≤54.

## Extra spectral and pair-occupancy filters

The old graph has nonprincipal eigenvalues 7 and -8. Consequently if $1_S$ is the indicator of $S$,
$$
\sum_{v\in S}\delta(v)=1_S^\mathsf T A1_S
 \ \le\ 57t^2/3250+7(t-t^2/3250)=t(7+t/65).
$$
The selected set $W$ has total degree in $S$ at least $F$, while every other vertex has degree at least $m$. Thus test $65[m(t-k-1)+F]\le t(455+t)$. This improves the minimum surviving support from 734 to 765. An additional occupancy check used in the replay: each selected $w_v$ sees precisely one of the old neighbors of $u$, namely $v$, since a second would form a four-cycle. It does not see $u$. Outside $u$ and its old neighbors in $S$ there are at most $t-1-\max(k,m)$ slots. Populate them with at least $\max(P,km)-k$ incidences from the $k$ selected $w_v$; apply the same balanced-occupancy inequality with at most $\binom k2$ pairs.

For a separate edge check, let $B$ be the least allowed opposite loss degree on an edge incident to a loss-degree-two vertex, from the necessary edge-pair inequality. If no such edge is allowed or $B\le2$, this extra test is unnecessary. Otherwise let $n_2$ be the number of vertices of loss degree 2 and $h$ the number of vertices of loss degree at least $B$. Each of the $n_2$ vertices has a unique pair of high-degree neighbors; repeating a pair gives a four-cycle. Thus $n_2\le\binom h2$ and $2n_2\le kh$, and also $n_2\le t-h$. Degree totals give $n_2\ge 3t+(B-3)h-2E$. Since no deleted edge joins two degree-two vertices, exactly $2n_2$ deleted edges touch this degree class. If $M_3$ is the maximum reciprocal weight among edges with both degrees at least 3, then
$$
t\le 2n_2 M+(E-2n_2)M_3.
$$
Together with $2n_2\le E$, these give a necessary integer interval for $n_2$ at each $h$. With the baseline test they exclude $E\le1589$. We take $M_3=0$ when there are no allowable pairs with both degrees at least 3. If $M\le M_3$, the replay skips this optional extra check, which only weakens the bound.

Run `node replay.js` to reproduce the baseline and the tightened integer bounds. The least surviving support parameters are $(k,t)=(40,765)$. An edge bound of 1590 first survives at $(42,829)$; this is survival of inequalities, not a graph. Freezing up to three additional complete branch stars beyond the anchor gives the same rounded thresholds in this calculation; no stronger claim of equality of distances is made.
