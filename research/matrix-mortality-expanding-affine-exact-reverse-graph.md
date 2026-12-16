# An exact reverse graph for expanding affine mortality

In the [rank-one seam of 2×2 mortality](https://github.com/eliottcassidy2000/math/blob/c1f4a9fc3b47b35d75d909f42719b31a1da000c8/research/matrix-mortality-three-generators-projective-seam-and-false-local-positives.md), assume each invertible letter acts in one rational projective chart as x ↦ a_i x+b_i where a_i is an integer with |a_i|≥2 and b_i is rational. Then mortality is decidable for any finite bank of these letters and rank-one separators. Both signs of a_i are allowed. The shared affine chart is part of the hypothesis; arbitrary upper triangular integer matrices have rational, not necessarily integer, slopes.

For each ordered pair of separators, read its source image and target kernel as points of the chart. Infinity is fixed by all the affine letters and cannot be reached from a finite point. Clear denominators simultaneously in all finite endpoints and the b_i by scaling the coordinate. Now there are integer endpoints and integer translations c_i. Start a reverse graph at finite target t. A predecessor of y for letter i exists on the integer lattice exactly if a_i divides y−c_i, and the predecessor is then (y−c_i)/a_i. Set

    R = ceil(max(|t|, max_i |c_i|/(|a_i|−1))).

The entire reverse graph stays in [−R,R]: at every edge, the triangle inequality gives |(y−c_i)/a_i| ≤ R. Forward orbits from any integer source stay integral, so no reverse branch relevant to the source has been dropped. Exhausting this finite graph is a two-sided decision procedure. A shortest word has length at most 2R, since it need not visit a state twice. A survivor gives the actual matrix word; a closed reachable set not containing the source certifies nonmortality for that ordered pair. This is a bound in the scaled numeric coordinates, not polynomial in bit length.

In the [free determinant-two counterexample](https://github.com/eliottcassidy2000/math/blob/a89afd2b1c3a241743681b289ed3a64b33832b4a/research/matrix-mortality-free-det-two-modular-false-positives.md), the reverse integer graph of zero is just {0}, although the modular graphs always admit a path from the source. The graph keeps the mark discarded by reduction: both exact divisibility and the bounded integer predecessor. This parallels keeping the height check next to the dyadic/ternary Collatz receipt, but there is an important asymmetry: all these inverse branches are contracting in real height, while Collatz inverse branches are not uniformly contracting.

Unrestricted M₂(3), including rational slopes with denominator >1 or lack of a common affine chart, does not follow.

## Rational extension: numerator and denominator primes must not cross

The same construction works for rational slopes with |a_i|>1, provided that at every prime p the nonzero valuations v_p(a_i) all have the same sign. Thus the slopes 3/2 and 5/4 are allowed together; 3/2 and 4/3 are not covered. Normalize finite endpoints and translations to integers by one common scale as before.

Let D be the set of primes in any slope denominator. At primes outside D, every forward-reachable value is integral. At p in D every reverse map x ↦ (x−c_i)/a_i preserves p-integrality, since c_i is integral and v_p(a_i)≤0 for all i. Starting at the integral target, the whole reverse orbit is integral at those primes. Hence every intermediate on a genuine connecting path must be integral at *all* primes. It is therefore safe to discard a noninteger predecessor, even though arbitrary forward paths may leave the lattice. The same real bound R gives a finite exact reverse graph. This is a local-to-global integrality argument: one direction supplies the mark at primes where the other direction can lose it.

Example: with f(x)=3x/2 and g(x)=5x/4+1, the exact reverse closure of target 5 is {5}; candidate predecessors 10/3 and 16/5 are discarded. Target 4 has an actual predecessor under neither map, but target 6 has predecessor 4 under f and predecessor 4 under g, giving two distinct one-letter certificates. The graph records both labels even though it stores the destination only once.
