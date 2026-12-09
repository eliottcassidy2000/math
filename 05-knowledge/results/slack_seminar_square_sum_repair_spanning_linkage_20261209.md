# Bounded-degree repair gives prescribed spanning linkages of prescribed sizes

The [all-endpoint matching repair](slack_seminar_square_sum_matching_repair_hamilton_connected_20261209.md) and [Euler's protected matching extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796859192049149?thread_ts=1796855245.499679) allow a different strengthening: several pairs can be prescribed independently, along with the sizes of the disjoint paths connecting them.

Fix constants \(\gamma,\delta>0\). Let \(H\) be any fixed spanning subgraph of the square-sum graph on \(N\) vertices with minimum degree at least \(\gamma\sqrt N\). With probability \(1-\exp(-\Omega_{\gamma,\delta}(N))\), one union of \(D(\gamma,\delta)\) independent uniform perfect matchings, restricted to the real vertices if a dummy is needed, has the following property simultaneously:

- remove any \(Z\) with \(|Z|\le(\gamma/2)\sqrt N\);
- prescribe any \(k\) disjoint endpoint pairs \((x_i,y_i)\) among the remaining vertices;
- prescribe integer sizes \(n_i\ge\delta N\) summing to \(N-|Z|\).

Then there are vertex-disjoint paths from \(x_i\) to \(y_i\), each on exactly \(n_i\) vertices, which together span the remaining graph. Necessarily \(k\le1/\delta\); this theorem does not claim arbitrarily many tiny paths. Repair edges need not be square-sum edges.

## Choose a partition before exposing the random repair

For one fixed query, partition the survivors into parts \(V_i\) of the prescribed sizes, forcing \(x_i,y_i\) into \(V_i\), and assign every other vertex by a uniform size-constrained partition. For any vertex and each part, among its \(\ge(\gamma/2)\sqrt N-O_\delta(1)\) unpinned square-sum neighbors, the number assigned to that part is hypergeometric with mean \(\Omega_{\gamma,\delta}(\sqrt N)\). The elementary hypergeometric lower-tail bound (or exposing a random sample without replacement) and the union bound over \(O_\delta(N)\) vertex-part choices give a partition with every induced minimum degree \(\ge\gamma'\sqrt N\), \(\gamma'>0\) depending only on \(\gamma,\delta\). Choose such a partition by any fixed rule that uses no repair randomness. This can be done separately for each query.

## A global matching still repairs each linear-sized part

Inside one fixed part, the Fourier small-set expansion proof applies with the original ambient \([1,N]\), since its upper convolution bound holds for all sets and its lower incidence count only uses the induced minimum degree. Thus components are linearly large in \(N\), and the protected artificial edge \(x_i y_i\) proof gives \(\Omega_{\gamma,\delta}(N^2)\) useful pairs within that part until a spanning cycle through the edge exists. Crucially there is no need for the restriction of an ambient matching to the part to itself be a perfect matching.

Expose an initial small fixed fraction of the pairs in each ambient matching. At every reveal, only that small fraction of ambient vertices is unavailable, so enough useful pairs *inside this part* remain to give a conditional success probability bounded below. A constant number of matchings gives enough successes, with failure \(\exp(-\Omega_{\gamma,\delta}(N))\). Remove the protected artificial edge to obtain the required endpoint path. The \(k\) partwise statements follow by union bound, not independence.

Finally the choice of all endpoint lists and integer sizes is polynomial for fixed \(\delta\), and the vertex deletion choices contribute only \(\exp(O_\gamma(\sqrt N\log N))\). The same repair works simultaneously for all queries. This construction allocates one collection of added edges to every length-and-endpoint prescription; it does not choose new repairs for different path partitions.
