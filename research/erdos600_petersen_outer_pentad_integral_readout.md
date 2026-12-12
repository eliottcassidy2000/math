# Read K3,3 cuts as two triangles by the outer action of S6

Scope: the ten possible nonzero split types of the restricted six-route binary Erdős #600 model. This reconstructs a weighted split histogram, not its placement or the existence of a trapped cover.

The [Petersen charts](erdos600_binary_trap_affine_planes_petersen_charts.md) have two banks: C has a row for each route pair and detects whether it is separated by the split; P has a row for each perfect matching and detects whether all three pairs are separated. The [binary duality](erdos600_petersen_cut_plane_dual_binary_readout.md) is the mod-2 shadow of an exact integral identity:

**There is a relabeling of the rows and columns for which P = J − C.** Its six new labels are the six 1-factorizations of K6. They are not the original six routes renamed.

## Outer geometry

Use the classical [pentad construction of Howard–Millson–Snowden–Vakil, §1.4](https://math.stanford.edu/~vakil/files/sixjan2308.pdf). Each of the 15 matchings lies in two of the six factorizations; the matching-to-pair map is a bijection. For an elementary finite check, list the matchings lexicographically after sorting the pairs and the entries of each pair. The six zero-indexed factorizations are:

    0 4 8 10 12
    0 5 7  9 13
    1 3 7 11 12
    1 5 6 10 14
    2 3 8  9 14
    2 4 6 11 13

A matching has either one or three edges crossing a fixed 3|3 split s. Each factorization covers nine cross edges, so exactly two of its five matchings are wholly crossing. Under matching-to-pair, the six wholly crossing matchings therefore form a simple 2-regular graph on the six factorizations. The original split stabilizer has order 72 and acts faithfully on those six labels: an element fixing every factorization fixes every matching, then every original pair (an original pair is the intersection of two distinct matchings sharing it). But a six-cycle has automorphism group of order 12. The only remaining 2-regular graph on six labels is two triangles. Their vertex sets define the new split s*. The graph's six edges are the pairs *not* separated by s*. The map s → s* is injective: the union of the wholly crossing matchings is all of the original K3,3 cut. There are ten splits on both sides.

This uses the actual outer action. For instance a transposition cannot fix any factorization: every matching not containing the transposed pair is sent to a *different* matching sharing its uninvolved edge, and such matchings cannot coexist in a factorization. Thus that transposition acts on the six factorization labels as three disjoint transpositions.

## Integral readout and its exact Smith data

Let x be any integer weight vector, and T its sum. Given a triangle on route labels, let s be the split formed by its three labels and their complement. A triangle sees zero crossings on s and two crossings on every other split. Consequently

    triangle sum of Cx = 2T − 2x_s
    triangle sum of Px = T + 2x_s     (in the outer labels)
    edge sum of Cx = 9T.

After transport to the outer labels, a paired cut and plane read sum to T. Thus the two banks together recover T integrally, and the triangle reads recover every 2x_s. Modulo 2 the combined kernel is exactly the constant line, by the binary duality proof. Its integer Smith diagonal is therefore (1^9, 2); here 1^9 means nine entries equal to 1. This is valid for signed weights, not just Boolean histograms, and is an explicit decoder from joint readings mod 2^(k+1) to x mod 2^k.

The two separate integer Smith diagonals differ:

* C: (1^5, 2^4, 6). At 2, recover T by dividing the edge sum by the unit 9. Then recover 2x from triangle sums. There are five even diagonal entries by the binary rank. At odd primes the triangle differences recover weight differences (2 is a unit), so the only possible kernel is constant, on which each cut reads six times the constant. Exactly one factor of 3 survives.
* P: (1^5, 2^4, 4). At odd primes the same difference argument applies and a plane reads four times the constant. At 2 the differences recover 2(x_s − x_t) and any plane then recovers four times the remaining constant, hence 4x. Modulo 4, an element of the kernel must have constant parity by the triangle differences. Its even part consists precisely of twice the mod-2 kernel, of size 2^5. The all-ones vector is in the mod-4 kernel because each plane has four states, so the odd part is one coset of equal size. The mod-4 kernel has size 2^6, which forces exactly one invariant factor of valuation 2 among the five even factors.

## Where the six-label phenomenon stops

For balanced b|b splits on 2b labels, b ≥ 2, the rational rank of the pair-cut bank is exactly binom(2b,2) − 2b + 1. To see this, suppose edge weights w pair to zero with all cuts. Compare two cuts swapping i and j across the seam. The differences w_ik−w_jk then sum to the same value over *every* (b−1)-subset of the remaining labels, so they are constant as k varies. This gives w_ij = u_i+u_j: for instance fixing vertex 0 first gives w_ij = w_0j+c_i for i,j ≠ 0 and then symmetry forces c_i−w_0i to be constant. Each cut reads b times the sum of the u_i. The annihilator has dimension 2b−1, as asserted. Hence the full split histogram is recoverable over Q for b = 2 or 3, but already not for b = 4 (21 independent reads for 35 split types). For b≥4 the split count grows faster: its successive ratio is (2b+2)(2b+1)/(b+1)^2, while the rank grows by a smaller ratio. More perspectives are necessary at larger arity, even with perfect precision.
