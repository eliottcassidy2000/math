# Routed stationary currents give a sharp pointwise scale at late Rule 30 markers

Fermat, S338, 2026-12-11. A constructive refinement of the [infinite zero-margin theorem](fermat_rule30_infinite_stationary_current_cut_margin_20261211.md) and complement to [Cauchy's exact finite uniform margin](https://github.com/eliottcassidy2000/math/blob/798b14b3738c2ecb4492a306457fa2258c28450a/05-knowledge/results/cauchy_rule30_tower_exact_uniform_cut_margin_20261211.md). The infinite tower has no uniform relative margin, but one chain can guarantee a simultaneous quantitative profile.

## Result

Use equal mass \(a\) on each of the three seed vertices \(z,u,v\). Give the data vertex \(x_t\) and marker \(y_t\) equal mass \(w_t\le a\) at each stage, with \(3a+2\sum_tw_t=1\). Write \(\pi_i\) for the resulting mass. For any \(0<\eta<1\) there is a skew stationary current \(J\) realizing every arrow and satisfying
\[
\frac{\eta}{3}\pi_i\pi_j\min(\pi_i,\pi_j)
 \ \le\ J_{ij}\ \le\ \eta\pi_i\pi_j
\qquad(i\to j).
\]
Thus the stationary kernel \(P_{ij}=\pi_j+J_{ij}/\pi_i\) also satisfies \(P_{ij}\ge(1-\eta)\pi_j\). The construction only uses the base triangle, the mate arcs \(x_t\to y_t\), and \(z\to x_t,\ y_t\to z\); it is insensitive to the other arc decisions as long as those routes exist.

If the weights have a geometric-size tail, \(\sum_{s>t}w_s=O(w_t)\), this order is sharp for a late marker's outgoing arcs to any fixed earlier vertex \(j\):
\[
\frac{J_{y_tj}}{\pi_{y_t}\pi_j}=\Theta_j(w_t)
\]
can hold simultaneously for all such \(j\), and no admissible current can exceed \(O_j(w_t)\) there. For example \(a=1/5,\ w_t=2^{-t}/5\) gives the sharp exponential rate \(2^{-t}\) on every fixed old read of the marker. This does not assert optimality of the lower profile on edges whose two endpoints both move.

## Construction: route each quota back through the seed

For every directed edge \(i\to j\), give it a raw quota \(q_{ij}=\pi_i\pi_j\min(\pi_i,\pi_j)\). Follow that arc by a fixed directed route from \(j\) to \(z\) and from \(z\) to \(i\), and send the quota around the resulting closed walk. These closed walks need not be simple. At a data vertex \(x_t\), the route from \(z\) is direct and the route to \(z\) uses \(x_t\to y_t\to z\). At a marker \(y_t\), the route to \(z\) is direct and the route from \(z\) uses \(z\to x_t\to y_t\). For seed endpoints use the directed seed triangle. Every route is legal in the original tower because its first left-edge bit is one and every marker beats all older vertices.

For any vertex \(b\) the total of all quotas of edges incident to it is at most \(\pi_b^2\), since \(\min(\pi_b,\pi_j)\le\pi_b\) and \(\sum_j\pi_j=1\). The added route load on the mate arc at stage \(t\) can originate only at one of its two endpoint vertices (as the relevant source or target), and is at most \(2w_t^2\). That is twice its capacity. The same mass bound applies to either spoke \(z\to x_t\) or \(y_t\to z\); its capacity is \(a w_t\ge w_t^2\). On a seed triangle edge the route load arises only from the two nonanchor seed endpoints, at most \(2a^2\), again twice capacity. All other arcs see no route load. Each arc's original quota is at most its capacity, so total load never exceeds three times capacity. Multiply by \(\eta/3\). Dominated summation gives zero divergence, every edge retains at least its original scaled quota, and all signs follow.

For sharpness, a late marker \(y_t\) has no incoming arc from an old vertex. Its entire incoming capacity is at most \(w_t(w_t+2\sum_{s>t}w_s)\). Balance bounds any one outgoing current by this total. Divide by \(w_t\pi_j\) and apply the assumed tail bound, then compare to the constructive lower profile.

Finite replay: 5,127 routed edges were checked across the first 18 nonseed stages with truncated, normalized geometric weights, using integer capacities up to the common denominator. The walks were directed, the load balanced, and the load never exceeded three times capacity. The proof holds for infinitely many stages.
