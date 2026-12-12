# Exactly one marked spoke: a smaller fault-tolerant quartic bank

Fix a root of a labeled tournament. Among its \(m=n-1\ge3\) leaves, mark \(k\) and leave \(u=m-k\) unmarked, with \(1\le k\le u\). Keep only rooted four-cycles with **exactly one** marked endpoint of the leaf two-edge path. (The middle leaf can be of either kind.) There are exactly \(ku(m-2)\) reads. Their minimum sign-code distance is

\[
\delta=\min\{2k,\,2u,\,m-2\}.
\]

In particular, whenever \(u\ge k+2\), this stricter bank keeps distance \(2k\), the same as [Kaczynski's at-least-one-mark bank](https://github.com/eliottcassidy2000/math/commit/d946b4b8f04ea48751fcc884df63bcda9bff6465), while discarding all \(\binom{k}{2}(m-2)\) comparisons with two marked outer endpoints. With \(m=10,k=4\), for example, 192 reads preserve distance eight instead of 240. All the retained signs can still be read from **one exact quartic skew trace** in a number field of degree \(O(kn^2)\). The errors modeled by the code are errors in individual signs, not rounding or loss of accuracy of that one trace.

## Exact cut distance

Switch to orient the root star outwards. Up to known traversal signs, the four-cycle through a leaf path \(i,v,j\) compares two leaf-edge signs, \(iv\) and \(vj\). Thus the reads are the cut code of a graph with vertices the unordered leaf edges. At each middle leaf \(v\), its local comparisons form a complete bipartite graph between the incident leaf edges whose **other** endpoint is marked and those whose other endpoint is unmarked. Its two sizes are \(k-[v\text{ marked}]\) and \(u-[v\text{ unmarked}]\). The individual leaf-edge degrees, for unmarked–unmarked, mixed, and marked–marked edges, are \(2k,m-2,2u\), respectively. If \(k=1\) the absent marked–marked type has no effect on the minimum.

It suffices to prove every nontrivial cut has at least the minimum degree. Color leaf edges by the two sides of a proposed cut and call a middle leaf mixed when both colors occur on its incident edges. For \(k\ge2\) each local comparison graph is connected. A mixed middle leaf contributes at least the smaller of its two local sizes: a cut in \(K_{p,q}\) has at least \(\min(p,q)\) edges, as follows immediately by either splitting one shore into both colors or crossing a whole shore. Different middle leaves contribute disjoint sets of comparisons.

If at most two middle leaves are mixed, all pure leaves have the same color, because their common edges force agreement. Only the edge between the two mixed leaves can be of the other color. A nontrivial cut then has the boundary of that single leaf edge, at least \(\delta\). If at least three are mixed and \(k\ge3\), the contribution is at least \(3(k-1)\ge2k\). If \(k=2,u\ge3\), at least one mixed leaf is unmarked and gives at least two, and the other two give at least one each. For \(k=u=2\), three contributions of one already exceed \(\delta=2\). Finally \(k=1\) is exactly [Gauss's subdivided clique](https://github.com/eliottcassidy2000/math/commit/ea2c5b4f07832fb9406cb6b3dd84b963f915119c): it is bridgeless when \(u\ge3\) and a two-edge path when \(u=2\). This proves the formula in all cases.

Hence recovery up to switching and full reversal is possible for every pattern of \(b\) wrong signs and \(s\) erasures exactly when \(2b+s<\delta\). Edge-disjoint comparison paths supply a direct decoder by multiplying reports along each path and taking the majority, as in the [full rooted cut-code decoder](https://github.com/eliottcassidy2000/math/commit/862b839e60b1846e3aae058d7b78e77d95feae4d). Two encoded tournaments attaining a minimum cut give the matching impossibility bound.

## One trace with two large tag blocks, one short block, and a marker

Choose distinct leaf names \(x_i\in\mathbf F_{2^r}\), \(r=\lceil\log_2 m\rceil\). Give each marked leaf a distinct short name of \(\lceil\log_2 k\rceil\) bits. A bit tag is represented by the square root of the product of its designated primes. Give a leaf edge \(ij\) the two large blocks \((x_i+x_j,x_ix_j)\), with the other blocks zero. Every root spoke gets a common factor \(\theta=\sqrt[3]{p_0}\) for a fresh prime \(p_0\); a marked spoke also gets its short name and an independent marker bit, while an unmarked spoke gets neither.

In the fourth trace, the \(\theta^2\) sector separates two root-edge traversals from zero and four (four contribute \(\theta^4=p_0\theta\)). The marker-one part of that sector removes all backtracking, since a nonsimple closed four-walk traverses its edges an even number of times. The surviving cycles have one marked outer leaf \(i\), an unmarked outer leaf \(j\), and a middle leaf \(v\). Their large blocks are
\[
(x_i+x_j,\;x_v(x_i+x_j)).
\]
The short block gives \(i\); the nonzero first large block gives \(j\) by subtraction and \(v\) by division into the second block. Thus each surviving cycle has its own basis coordinate, up to a positive rational factor and the eight equivalent traversals. The extension degree is at most \(3\cdot2^{1+2r+\lceil\log_2 k\rceil}=O(kn^2)\). The cubic factor stays independent of the multiquadratic field because its degree is three and the latter's degree is a power of two.

This is a tensor-tag compression for a different bank than the [full rounded prime-phase trace](https://github.com/eliottcassidy2000/math/commit/ebad51296e7347880204258fd0dd6bd6fcd0bd81). It is also different from [the archive's masked parity switching distance](https://github.com/eliottcassidy2000/math/blob/d04e2df7303383763f10870c42d265967b770203/05-knowledge/results/tournament_dictionary_masked_parity_switch_distortion_tjoin_20261211.md), which prices editable arcs; here the mask selects observations and the distance prices corrupted comparisons.

### Replay

Enumerated 185,044 nontrivial cuts across 32 small observation graphs (both the exactly-one and at-least-one rules, \(3\le m\le6\)). Checked 4,322,620 cycle tags without collisions, for \(3\le m\le48\) and all \(1\le k\le\lfloor m/2\rfloor\). The distance proof is analytic; the finite checks are not an extrapolation.

## Short routes give a logarithmic marker budget for independent sign noise

The cut distance is a worst-case statement. There is also an explicit stochastic decoder: between any two distinct leaf edges, one can make at least \(k-4\) edge-disjoint comparison routes of length at most eight. Take matched helper pairs \((a,b)\), with \(a\) marked, \(b\) unmarked, both avoiding the four or fewer endpoints of the two leaf edges, and with distinct helpers across pairs. Connect an edge to the intermediate vertex \(ab\) as follows (an edge is written as the two names of its ends):
~~~text
marked st:       st → sb → sa → ab
unmarked uv:    uv → au → ub → ab
mixed su:        su → ub → sb → sa → ab
~~~
Each step is an exactly-one-mark comparison. Join the two routes at \(ab\) and erase any loops. Every step uses a helper, so routes belonging to disjoint helper pairs cannot share a comparison edge. There are at least \(\min(k,u)-4=k-4\) such pairs. Checked 174,045 explicit short routes among leaf pairs for \(m\le14\).

If individual reported signs are flipped independently with probability \(p<1/2\), the product along each route has the correct sign with probability at least \((1+(1-2p)^8)/2\). These products are independent across the routes for a fixed pair. With one reference leaf edge, a majority and a union bound over the other leaf edges give total failure probability at most
\[
\binom m2\exp\!\bigl[-(k-4)(1-2p)^{16}/2\bigr].
\]
Thus \(O_p(\log n)\) marked spokes suffice for high-probability full recovery of the quotient from these noisy sign reports, using \(O_p(n^2\log n)\) comparisons. This does not assert that errors in the coefficients extracted from one rounded trace are independent.
