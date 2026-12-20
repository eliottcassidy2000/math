# All distance layers give a discounted overlap obstruction

Let d(v) be undirected graph distance from the marked entrance s in the filtered overlap graph, and let V be uniform over the Q overlap words. For an admissible geometric path histogram, or any convex mixture of such histograms from s, its distance from the uniform edge-word law satisfies

    TV ≥ (1−E[q^d(V)])/(1+q),     0<q<1.

The [remote-vertex bound](https://github.com/eliottcassidy2000/math/blob/39a614ccb731e1b5d19b18ce9508cd96c7bffe8d/research/nemenyi-gilbreath-long-overlap-remote-state-balance-cost.md) keeps only distances up to two. The new bound adds every layer, and its first-order coefficient as q↑1 is half the mean distance. This agrees with [the exact convex-hull first variation for palindromic entrances](https://github.com/eliottcassidy2000/math/blob/526780b429d6e33c9948ea1c155d3e1ab579a1cd/research/erdos-gilbreath-overlap-discounted-flow-obstruction.md#exact-first-order-constant-in-the-convex-hull-for-palindromic-starts); at finite q it is a lower bound, not an exact formula.

Set φ_j=(q^j−q)/(1−q), so φ_0=1 and φ_(j+1)=qφ_j−q. Use φ(v)=φ_(d(v)). Along a directed edge distance is unchanged or changes by one. The discounted difference f(u,v)=φ(u)−qφ(v) therefore lies in [−q,1]:
- going inward gives exactly −q;
- going outward gives (1−q²)φ_j+q², which lies in that interval since −q/(1−q)≤φ_j≤1;
- a level edge gives (1−q)φ_j, also in that interval.

By discounted balance, the expectation of f on the actual histogram is (1−q)φ(s). On uniform words the two marginals are uniform, so its expectation is (1−q)E φ(V). Their difference is 1−E[q^d(V)]. The oscillation of f is no larger than 1+q, proving the result. Equivalently, each vertex at distance d contributes its geometric series 1+q+…+q^(d−1) to the lower-bound numerator before multiplying by (1−q).

This holds for every particular filtered residue tape, including consecutive-prime inputs, but does not assert prime or single-tape attainment of the bound.
