# Same-order adjacent-cap gains by transferring whole triangle packets

Write a cap-one graph for a simple graph in which every edge has exactly one triangle. Replace its vertices by nonempty independent fibers of sizes $w_v$, and every base edge by a complete bipartite join. Its edge count is $E(w)=\sum_{uv\in E}w_uw_v$. For a lifted edge above $uv$ the number of triangles is exactly $w_z$, where $z$ is the unique third vertex of the base edge. Thus a size vector in $[1,b]$ gives cap $b$. This marked third vertex, not a count of all overlaps, is the datum needed to keep the move legal.

## Theorem

Fix $b\ge2$ and any $w_v\in[1,b]\cap\mathbb Z$. Suppose $2r$ vertex-disjoint base triangles use only vertices with $w_v\ge2$. Pair the triangles arbitrarily as $A_i,B_i$. There is a same-order cap-$(b+1)$ lift with at least
$$
 E(w)+\sum_{i=1}^r(6-e_G(A_i,B_i))\ \ge\ E(w)+3r
$$
edges. The sizes change by at most one. No regularity, binary triangle kernel, or symmetry of the size vector is assumed.

For each pair flip a fair sign $s_i$ independently and set $x_v=s_i$ on $A_i$, $x_v=-s_i$ on $B_i$, and zero elsewhere. The sizes $w+x$ are in $[1,b+1]$ and have the original sum. Expand
$$
E$w+x$-E(w)=\sum_v x_v\sum_{u\sim v}w_u+\sum_{uv\in E}x_ux_v.
$$
The first term has mean zero, even for arbitrary weighted degrees. Interactions between *different* pairs also have mean zero. Within a pair the six triangle edges each give $+1$; each cross-edge gives $-1$. Cross-edges form a matching: an outside vertex seeing two vertices of a triangle would give their edge a second page. The displayed gain follows by averaging. The maximizing assignment need not be found: conditional expectation gives a deterministic choice in polynomial time by exposing one pair at a time. The bound of three for a single prescribed pair is sharp: join the triangles by a perfect matching, and give each matching edge its own private page vertex. With constant starting sizes the two signs both gain exactly three. This is sharp for the prescribed move, not for all possible repairs.

For uniform (w=b), let $e$ and $\Delta>0$ be the base edge count and maximum degree. Greedy disjoint packing produces at least $2e/(9\Delta)$ triangles: there are $e/3$ triangles and one choice eliminates at most $3\Delta/2$. Hence the gain is at least $e/(3\Delta)-3$, at the same vertex count. This applies to every complete $b$-blow-up of a cap-one graph including bases whose parity kernel has no usable small mark. It does not compare with the unknown cap-$b$ extremizer unless that extremizer is a lift of this type.

## An exact bridge back to the parity-cut construction

For a regular cap-one base with $n\ge 4$ vertices, let $L$ be an even-triangle cut of size $0<k<n/2$, and write $m=n-k$. Put $x=-1$ on $L$, $x=+1$ on a uniform $k$-subset of its complement, and zero otherwise. A uniform size $b\ge2$ makes this legal at adjacent caps. It is also legal at $b=1$: deleting $L$ spoils no triangle of a surviving edge. Because the base is regular and $\sum x=0$, the linear term is exactly zero. The proportions of edges in $L$, crossing the cut, and in its complement are (k/(2n), k/n, 1-3k/(2n)). The expected quadratic gain is exactly
$$
 e\left[\frac{k}{2n}-\frac{k^2}{nm}+
 \left(1-\frac{3k}{2n}\right)\frac{k(k-1)}{m(m-1)}\right]
 =\frac{e\, k(n-3)(n-2k)}{2nm(m-1)}.
$$
This is the same absolute gain as the [cap-one parity-cut repair](https://github.com/eliottcassidy2000/math/blob/12b2cc3a3382c18ffa9f16a59c7a36c24e12c9ca/research/erdos600_same_order_gain_triangle_parity_cut_20261214.md), now valid at every adjacent cap on the marked lifts.

The paired transfer also has a larger-step version: put `+a` and `−a` on each triangle pair, with integer `a ≥ 1` and marked sizes at least `a+1`. The adjacent-cap argument becomes a cap-`(b+a)` construction, and its guaranteed gain is multiplied by `a²`. For unequal inter-triangle contact counts, use minimum-weight pairing on the packed triangles before choosing signs. If there are an even number of packed triangles, the expected penalty for a uniform pairing is their total cross-edge count divided by one less than their number.

## Mechanism and scope

The two moves separate the roles formerly assigned to a single parity cut. The third-vertex register controls the triangle cap. The paired signs cancel the linear size response and interactions between pairs while retaining the positive quadratic term inside each pair. The input from [the missed-interaction atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/hidden-mixed-direction/README.md) is to retain that signed second term rather than trying to reconstruct it from weighted degrees. The unrestricted Erdős #600 gap is not proved.
