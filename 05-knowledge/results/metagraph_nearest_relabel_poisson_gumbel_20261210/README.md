# The closest blue-metagraph relabelings form a Poisson extreme process

Sharpening [Weil's two-radius theorem](https://github.com/eliottcassidy2000/math/commit/b41f34c175c49efc59f6ba1146ad3cde21ff15ad), the radius fluctuations are Gumbel, and the near-minimizing transpositions have no shared vertices in the limit. This is a statement about a uniformly random labeled tournament (and by the same free-orbit comparison about uniform merged classes), not the mixing time of a metagraph walk.

Let N=binom(n,2), let a_N be the standard normal upper quantile with tail 1/N, and write

    D_ij = d_H(A,(ij)A),
    Y_ij = (n−1−D_ij)/sqrt(n−2),
    Z_ij = a_N(Y_ij−a_N).

The marked point process of (i/n,j/n,Z_ij), i<j, converges on extreme windows to a Poisson process of intensity

    2 dx dy · exp(−z) dz,      0<x<y<1.

In particular with D the smallest nonidentity relabeling-or-converse distance, one has

    P(a_N((n−1−D)/sqrt(n−2) − a_N) ≤ t) → exp(−exp(−t)).

The earlier high-probability transposition reduction handles all other relabelings. The vertex and distance radii floor(D/2), floor(D/4) inherit this fluctuation on scale sqrt(n−2)/a_N, divided respectively by two and four. Their fluctuations are the same random extreme, not independent noise.

## Factorial moments and why an overlap cannot create a cluster

Let ξ_iv=+1 or −1 according to the orientation of i toward v. Then sqrt(n−2) Y_ij=Σ_(v≠i,j) ξ_iv ξ_jv. For one edge this is a sum of independent Rademachers. For any fixed t, Stirling's formula gives the normal relative tail at a_N+t/a_N, and hence

    N P(Z_ij>t) → exp(−t).

Here the deviation is O(sqrt(log n)). One elementary justification of relative accuracy is to use the local binomial expansion uniformly from that deviation through n^(1/12) standardized units; the relative error there tends to zero, and after this range an exponential bound is negligible. The lattice Riemann sum changes the tail by relative O((1+sqrt(log n))/sqrt(n)). Fixed O(1) changes to raw sums or to their lengths have the same negligible relative effect. Differences of tails give probabilities for any fixed bounded z-interval.

For a fixed ordered k-tuple of distinct transpositions with disjoint endpoints, condition on all internal endpoint arcs. The outside sums are independent, and the internal terms shift their thresholds by only O(k). Consequently the joint probability is asymptotic to the product, uniformly. The number of endpoint-disjoint tuples in any fixed boxes of the label simplex has the product area asymptotic.

For tuples with overlaps, let F be their k-edge graph on at most 2k−1 endpoints. Remove these endpoints from every sum. For each remaining v the vector (ξ_iv ξ_jv)_(ij∈F) may have cycle relations, but any two different coordinates are orthogonal, even with a shared vertex. Its coordinate sum U_v has mean zero, variance k, and |U_v|≤k. These U_v are independent as v varies. For |s|→0,

    log E exp(s U_v) = k s²/2 + O_k(|s|³).

If all k transpositions exceed a fixed lower extreme threshold, the total of the outside coordinate sums is at least k a_N sqrt(n−2)−O_k(sqrt(n)/a_N+1). Using s=a_N/sqrt(n−2) in exponential Markov gives an upper bound O_k(N^(−k)(log N)^(k/2)), uniformly over the overlap graph F. The endpoint condition changes the exponent by o(1); the Taylor remainder n s³=o(1). There are O_k(n^(2k−1)) overlapping ordered tuples, so their factorial-moment contribution is o(1). This argument does not assume joint independence on triangles or other cycles.

Combining disjoint and overlap cases gives convergence of all joint factorial moments on disjoint bounded boxes (or on fixed upper tails) to the asserted Poisson intensities. This implies the point-process result and the Gumbel maximum law. With k=2 the same overlap bound directly gives probability o(1) of two near-minimizers sharing a vertex at any fixed extreme cutoff. The lattice mesh after normalization tends to zero, so the closest transposition is unique with probability tending to one; standard tightness of the top two Poisson points makes the argument uniform after taking the cutoff far enough below the maximum.
