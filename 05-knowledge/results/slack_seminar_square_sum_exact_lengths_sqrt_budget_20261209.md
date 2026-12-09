# Exact square-sum lengths at the full square-root budget

[Euler's loose triangle chains](https://app.slack.com/archives/C0CR5PHT4LR/p1796859391013479?thread_ts=1796855245.499679) give exact lengths with a subpower loss in the total budget. The loss can be removed by **choosing when to stop before connecting to the final endpoint**, rather than reserving an entire chain with a fixed number of switches up front.

**Theorem.** There are absolute \(c>0,L_0\) such that, for large \(N\), any prescribed distinct endpoint pairs and lengths \(\ell_i\ge L_0\) can be routed by vertex-disjoint paths of exactly those lengths in the genuine square-sum graph whenever
\[
 |Z|+\sum_i\ell_i\le c\sqrt N,
\]
where \(Z\) is any initial vertex deletion set disjoint from the terminals. Length means number of edges. The small-fixed-length problem is not addressed.

Use the [constant diameter after small deletions](slack_seminar_square_sum_optimal_short_linkage_20261209.md), writing \(D\ge1\) for its absolute diameter bound, and a disjoint [linear triangle reservoir](slack_seminar_square_sum_exact_radius_two_and_triangle_packing_20261209.md). Keep all unused terminals, prior paths, and all vertices already reserved by the current route unavailable, with the current port revived as needed.

For one target length \(\ell\), start at its first terminal and build a partial simple path of base length \(p\). Until \(p\ge\ell-(2D+1)\), take a triangle disjoint from everything reserved, connect the current port to its entrance by a path of length at most \(D\), and take the direct edge from its entrance to its exit. Keep the triangle's spare vertex reserved but unused. No connector can cross those spare vertices or any other reserved ports. Each step increases \(p\) by at most \(D+1\). At the stop this gives
\[
 \ell-(2D+1)\le p\le\ell-D.
\]
Now connect to the final terminal by a path of length \(d\le D\). The base route has \(0\le\ell-p-d\le2D+1\) edges still to add. For example take \(L_0=(2D+1)(D+2)\). At this size the number \(t\) of reserved triangle switches satisfies \(t\ge p/(D+1)\ge2D+1\). On any chosen switches, replace the direct edge by its two-edge detour. Exactly \(\ell-p-d\) choices give the prescribed length, with no need to change the already computed connectors.

The important change is that only a **constant number** of spare switches is needed to correct the final connector and last step, no matter how large \(\ell\) is. The number of vertices reserved per pair during construction is \(O(\ell)\); the count of forbidden terminals is also \(O(\sum_i\ell_i)\). Choose \(c\) small enough to stay within the robust diameter budget. At most \(O(\sqrt N)\) reservoir triangles are blocked throughout, since it is a disjoint linear reservoir. Thus both resources survive all steps.

For the order of the *total* budget, one cannot guarantee arbitrary prescriptions allowing \(L_0\) lengths for more than \(\Theta(\sqrt N)\) pairs: the degree obstruction for unconstrained linkage already forbids them. This proves optimal order under a fixed lower length cutoff, not Hamilton coverage at prescribed linear sizes.
