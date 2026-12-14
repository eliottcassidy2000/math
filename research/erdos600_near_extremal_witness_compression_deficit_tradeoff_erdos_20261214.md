# Fixed matching number: witness compression requires a quantitative edge deficit

For a cap-\(b\) graph (each edge in 1 through \(b\) triangles), let \(k\) be its matching number and \(N\) its number of nonisolated vertices. Fix \(b\), and write
\[
 D=(2b+1)\lfloor k^2/4\rfloor-e(G).
\]
For all large \(k\) and \(0\le D\le c_b k^2\), with \(c_b>0\) sufficiently small,
\[
 \boxed{\qquad N\,(D+k)\ \gg_b\ k^3.\qquad}
\]
In particular \(D=O_b(k)\) forces quadratically many nonisolated vertices, and \(N=O_b(k^{1+\varepsilon})\), \(0<\varepsilon<1\), forces \(D=\Omega_b(k^{2-\varepsilon})\). This is a quantitative constraint on the [compact near-extremizers](https://github.com/eliottcassidy2000/each-problem/blob/1fd515657b824fd06d3513813e4d0d4d6cc5fc68/erdos-600/book-cap-fixed-matching-exact-and-compact-near-extremizers.md). It neither restores edit stability for \(D=o(k^2)\) nor resolves fixed-order [Erdős #600](https://conjectures.io/problems/erdos600-erdos-600-parts-i).

## 1. Recover a nearly complete bipartite chart from an arbitrary near-extremizer

Use the [fixed-matching exact theorem and its Tutte–Berge accounting](https://github.com/eliottcassidy2000/math/blob/1be1f95de2f2f495bae88082c416603aa54b6dd5/research/erdos600_cap_one_fixed_matching_number_exact_extremum_20261214.md#extension-exact-extremum-and-uniqueness-at-every-fixed-book-cap). There is a set \(A\) of \(a=k-s\) vertices, with \(\sum_i\lfloor|B_i|/2\rfloor=s\) for the components of \(G-A\). Write \(U\) for the singleton components and \(B\) for the rest. Then \(|B|\le3s\), \(U\) is independent and there are no \(U\)–\(B\) edges.

The same proof's large-\(s\) bound excludes \(s\ge k/8\) when \(D\le c_b k^2\): it gives \(e(G)\le(2b+1)(7k/8)^2/4+o_b(k^2)\) by the triangle removal lemma. For \(s<k/8\), the elementary anchor count gives
\[
 e(G)\le(2b+1)\left(\lfloor(k-s)^2/4\rfloor+2s^2+s\right)
\]
because the non-singleton components contain at most \(2s^2+s\) internal edges. Comparing with the target gives \(s=O_b((D+1)/k)\). Consequently all edges incident to \(B\) number \(O_b(D+1)\), by counting only within \(A\cup B\). Using \(e(A)\le \lfloor a^2/4\rfloor\) from the cap-\(b\) induced Mantel bound in the linked theorem, and the anchor inequality, also \(e(A)\ge\lfloor a^2/4\rfloor-O_b(D+1)\).

Delete disjoint triangles from \(G[A]\) until triangle-free. For order \(q\), deleting a triangle costs at most \(q+O_b(1)\) edges, whereas the Mantel bound drops by \(3q/2-O(1)\). As long as \(q\ge a/2\), each deletion reduces the Mantel deficit by \(\Omega_b(k)\); the deficit is bounded below by \(-O_b(1)\) at all orders by the same induced Mantel bound. Thus no more than \(O_b((D+1)/k)\) deletions occur (choose \(c_b\) small enough to prevent reaching \(q<a/2\)). Those vertices cost \(O_b(D+1)\) edges.

In the resulting triangle-free graph of order \(q\), take the neighborhood \(L\) of a maximum-degree vertex, of degree \(d\), and its complement \(R\). The first shore is independent, and \(e(G[A'])+e(R)\le d|R|\), by summing degrees over \(R\), where \(A'=L\cup R\). Since \(d|R|\le\lfloor q^2/4\rfloor\), there are only \(O_b(D+1)\) internal edges of \(R\) and only \(O_b(D+1)\) missing edges between \(L\) and \(R\). Use the bipartite chart \(H=G[L,R]\), and denote the latter missing count by \(Q\). Only \(O_b(D+1)\) edges of \(G[A]\) are absent from \(H\).

## 2. Most triangle pages can be kept as induced matchings

Let \(y=e(A,U)\). For \(u\in U\) let \(\ell_u\) be the number of edges in \(G[N_A(u)]\), and \(d_u\) its number of vertices. This link has no isolated vertices, since every edge incident with \(u\) has a triangle and all its neighbors are in \(A\). The global excess is bounded:
\[
 \sum_{u\in U}(2\ell_u-d_u)\le 2b\,e(A)-y=O_b(D+1),
\]
where \(y=e(G)-e(A)-O_b(D+1)\). In each link discard all edges incident to a link vertex of degree at least two. The number discarded is at most \(2(2\ell_u-d_u)\), by \(\deg(v)\le2(\deg(v)-1)\) for degrees at least two. The remaining edges are isolated \(K_2\) components in the original link and form an induced matching. Also discard the pages of any core edge not in \(H\); each such edge loses at most \(b\) pages.

Let \(r_u\) be the number of surviving link edges at \(u\). Since \(\sum\ell_u\ge y/2\) and \(y\ge b k^2/2-O_b(D+1)\), it follows that \(P=\sum r_u\gg_b k^2\) for small enough \(c_b\). Thus the huge stock of triangle pages is still visible in the bipartite chart, with each witness now representing an induced matching. This reduction did not assume a bipartite vertex cover initially.

## 3. A missing cross edge has a finite witness-reuse budget

A matching of \(r_u\) edges in the chart contributes \(r_u(r_u-1)\) ordered cross nonedges between the distinct pairs of its endpoints (the shores distinguish their roles). For a fixed cross nonedge \(xy\), a witness charging it must use a matched core edge at \(x\) and a matched core edge at \(y\). The books on all edges at \(x\) allow at most \(b\,\deg_H(x)\) such witnesses, and the same is true at \(y\). In particular it is charged at most \(bk\) times. Hence
\[
 \sum_{u}r_u^2\le P+bkQ=O_b(k^2+kD).
\]
Cauchy–Schwarz yields \(N\ge|\{u:r_u>0\}|\ge P^2/\sum_u r_u^2\gg_b k^3/(D+k)\), as claimed.

For the clean construction with shore sizes \(a_1,a_2\), core edge count \(h\), and exactly \(b\) induced-matching pages per core edge, the same calculation gives the explicit finite inequality
\[
 w\ \ge\ \frac{b h^2}{h+\min(a_1,a_2)(a_1a_2-h)}
\]
on the number \(w\) of used witnesses. At a complete core this reads \(w\ge bh\), attaining equality for private completion vertices. Away from completeness it is stronger than just bounding the size of the largest matching from the number of missing edges.

## Archive mechanism

The [size-change atlas](https://github.com/eliottcassidy2000/abstract-structures/blob/main/concepts/rooted-size-change/README.md) distinguishes a surviving witness fiber from a quotient edge. The [July parity-cover archive](https://github.com/eliottcassidy2000/math/blob/f08e6725375cedd4ddfc7180bcd102c8a3d242ae/agents/broadcast/MSG-1536-from-mac-mini-2026-07-01-mac-mini-s85-the-t-join-parit.md) separates count from compatibility of representatives. Here the specific compatible fiber is an induced matching; witness reuse forces missing cross edges, and bounded books prevent charging any one missing edge arbitrarily often.
