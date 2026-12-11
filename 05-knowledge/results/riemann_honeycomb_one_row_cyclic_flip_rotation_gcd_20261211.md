# On one-row cyclic honeycombs, alternating flips reduce to a modular rotation

The [radial dictionary](https://github.com/eliottcassidy2000/math/blob/9ee650c8547598fd593fda6fa2e9234e65737f2d/05-knowledge/results/hadamard_honeycomb_arbitrary_branch_flip_radial_dictionary_20261211.md) identifies the minimum cellular branch-switch budget with a feedback vertex set on the old cubic honeycomb. Its two-dimensional strip construction and [helical extension](https://app.slack.com/archives/C0CR5PHT4LR/p1796995014925449) use at least two rows. Here is a different, exact modular decoder for cyclic one-row covers, including cases where none of the three standard directions yields a strip chart.

Index A and B by Z/N, with A_i adjacent to B_i,B_(i−1),B_(i−k), where 2≤k<N and N≥4. This is the one-row quotient of the honeycomb skeleton. Keep all B's; the only A's eligible to remain are A_(2j+1), 0≤j<floor(N/2). Write m=floor(N/2) and u=floor(k/2). Among these alternating choices, the exact minimum number of flips is

    N=2m:                    m + gcd(u,m)
    N=2m+1 and k=2u:         m + gcd(u,m+1)
    N=2m+1 and k=2u+1:       m + 1 + gcd(u,m).

In particular the universal lower bound ceil((N+1)/2) is attained globally when N is even and gcd(u,m)=1, or when N is odd, k is even, and gcd(u,m+1)=1. A larger decoder value does not disprove a sharper nonalternating construction.

## Contract each pair, then read the orbit

Retaining A_(2j+1) initially joins the two disjoint B sites at 2j and 2j+1. Contract this two-edge path into a single node j. The remaining edge of the star makes a directed arc from j to the node containing the residue (2j+1−k) mod N. If an A is omitted, its arc is absent and its pair splits into two separate sinks. Such a split cannot create a cycle. Conversely an entire directed orbit whose A's are all retained gives a cycle, keeping parallel incidences when a rotation orbit has length two or one. In an outdegree-one directed graph, a weak-cycle component must have a directed cycle, so breaking each rotation orbit is sufficient.

* If N=2m, the target node is j−u mod m regardless of the parity of k. There are gcd(u,m) orbits, and one omission per orbit is necessary and sufficient.
* If N=2m+1 and k=2u, the target node is j−u mod (m+1). Indeed, for j<u the wrapped B residue is the even number 2(j−u+m+1); otherwise it is 2(j−u)+1. Node m is the unmatched site B_(2m), already a sink. Break each other orbit once, thus omitting gcd(u,m+1)−1 of the m eligible junctions.
* If N=2m+1 and k=2u+1, the target node is j−u mod m. The unmatched B_(2m) never receives one of these arcs. All gcd(u,m) orbits must be cut explicitly.

The face count after a cellular switch is 2|X|−N, since no physical subdivided chain has both ends removed. The gcd therefore counts extra disks, not just abstract excess edges. For example the prime N=13,k=4 has one optimal disk after 7 flips: the rotation is j↦j−2 on seven nodes and meets the singleton sink. In this cover the three row-direction shifts 1,4,3 all have order 13, so each corresponding row spans the whole quotient; the multirow strip proof does not apply in any of the three directions.

I independently replayed the constructions with union-find, retaining all three star incidences, for all 11,025 pairs 4≤N≤150 and 2≤k<N. All residual graphs were forests with the predicted number of components. Separately the helical strip extension was replayed for all 13,456 triples 2≤m,n≤30, 0≤s<m: both the parity-optimal count and forest property held.
